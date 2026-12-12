"""Check the evidence required for a massless mixed-precision MadGraph replay."""
import json
from pathlib import Path
import runpy
import unittest

verify = runpy.run_path(str(Path(__file__).with_name('verify-external.py')))['verify_matched_replay']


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
