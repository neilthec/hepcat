"""Check the evidence required for a massless mixed-precision MadGraph replay."""
import json
from pathlib import Path
import runpy
import tempfile
import unittest

checker = runpy.run_path(str(Path(__file__).with_name('verify-external.py')))
verify = checker['verify_matched_replay']


def sample():
    passed = dict(Kind='FixedHelicity', Helicities=[2, -2], Passed=True, Status='PASS',
                  ExpectedExactZero=False, RequestedPoints=100000, GeneratedPoints=100000,
                  ComparedPoints=100000, MaximumRelativeError=1e-13, Mismatches=0, EvaluationErrors=0, FirstFailure=None)
    total = dict(passed, Kind='PolarizationSum', Helicities=[])
    raw = dict(passed, Passed=False, Status='FAIL', Mismatches=2,
               FirstFailure=dict(Point=3650, HEPCATValue=1.5964722048792e-10,
                                 MadGraphValue=1.596471567350939e-10))
    event = dict(RowIndex=0, Point=3650, OriginalHEPCATValue=1.5964722048792e-10,
                 HEPCATValue=1.5964715673509395e-10, MadGraphValue=1.596471567350939e-10)
    return dict(Rows=[passed, total], ReferenceChartComparison=dict(Status='FAIL', Seed=961813, Rows=[raw, dict(total)]),
                NativePrecisionComparison=dict(Seed=961813), UnprojectedBinary128Comparison=dict(Seed=961813),
                MaximumChartComponentChangeOverBeamEnergy=1.01e-16,
                SPINASPrecisionBuildJSON=json.dumps(dict(Status='READY', MantissaBits=113,
                                                         InputSourcesSHA256={'process.cpp':'1'*64})),
                PrecisionBuildJSON=json.dumps(dict(Status='READY', MantissaBits=113,
                                                   MatrixAndArchiveSourcesSHA256={'matrix.f':'2'*64})),
                ChartMismatchPoints=[[3650, 95000], []], MatchedBinary128=[event, dict(event, Point=95000)])


class MatchedReplay(unittest.TestCase):
    def test_madgraph_only_requires_complete_six_point_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            check = checker['verify_external']
            exits = directory/'engine-exits.tsv'
            exits.write_text('configuration\tcalchep\tmadgraph\n0\tSKIPPED\t0\n')
            states = [[0,0,0,0,0,h] for h in (-2,2)]
            config = dict(HelicityConfigurations=states,Spin2=[0]*5+[2],Masses=[1]*5+[0])
            (directory/'madevent-config.json').write_text(json.dumps(config))
            (directory/'madgraph-comparison.log').write_text('MadGraph helicity validation: PASS\n')
            fixed, summed = sample()['Rows']
            rows = [dict(fixed,Helicities=h) for h in states] + [summed]
            for row in rows:
                row.update(Points=100000,MaximumAbsoluteError=1e-23)
            report = directory/'madgraph-comparison.json'
            report.write_text(json.dumps(dict(Passed=True,Status='PASS',Rows=rows,Seed=961813)))
            self.assertEqual(check(directory,100000,961813),('SKIPPED',2))
            for legs, both in [(4,False),(5,False),(6,True)]:
                with self.assertRaisesRegex(ValueError,'Incomplete external'):
                    check(directory,100000,961813,legs,both)
            with self.assertRaisesRegex(ValueError,'seed'):
                check(directory,100000,1)
            with self.assertRaisesRegex(ValueError,'Incomplete MadGraph'):
                check(directory,100001,961813)
            for subset in (rows[:2],rows[1:],rows+[summed]):
                report.write_text(json.dumps(dict(Passed=True,Status='PASS',Rows=subset,Seed=961813)))
                with self.assertRaisesRegex(ValueError,'helicity rows'):
                    check(directory,100000,961813)
            exits.write_text('configuration\tcalchep\tmadgraph\n0\t0\t0\n')
            with self.assertRaises(FileNotFoundError):
                check(directory,100000,961813)

    def test_preserves_non_replayed_rows_and_rechecks_all_outliers(self):
        verify(sample(), 100000, 961813)
        verify({}, 100000, 961813)  # No matched replay was needed.

    def test_incomplete_or_inconsistent_replay_is_rejected(self):
        for change in (
                lambda r: r.pop('ReferenceChartComparison'),
                lambda r: r.pop('ChartMismatchPoints'),
                lambda r: r['Rows'][0].update(MaximumRelativeError=1e-5),
                lambda r: r['MatchedBinary128'][1].update(Point=80423),
                lambda r: r['ChartMismatchPoints'][0].append(95000),
                lambda r: r['MatchedBinary128'].pop(),
                lambda r: r['MatchedBinary128'][1].update(Point=3650),
                lambda r: r['MatchedBinary128'][1].update(Point=100001),
                lambda r: r['MatchedBinary128'][1].update(HEPCATValue=float('nan')),
                lambda r: r['MatchedBinary128'][1].update(HEPCATValue=1.5964722048792e-10),
                lambda r: r['MatchedBinary128'][1].update(HEPCATValue=0, MadGraphValue=1e-24),
                lambda r: r['ReferenceChartComparison']['Rows'][0].update(ExpectedExactZero=True),
                lambda r: r['ReferenceChartComparison']['Rows'][0].update(EvaluationErrors=1),
                lambda r: r['Rows'][1].update(Mismatches=1),
                lambda r: r.update(MaximumChartComponentChangeOverBeamEnergy=1e-10),
                lambda r: r['NativePrecisionComparison'].update(Seed=0)):
            record = sample()
            change(record)
            with self.subTest(record=record), self.assertRaises(ValueError):
                verify(record, 100000, 961813)


if __name__ == '__main__':
    unittest.main()
