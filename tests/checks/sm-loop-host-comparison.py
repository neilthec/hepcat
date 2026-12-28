"""Exercise the matching criteria with synthetic survey records, without external software."""
import contextlib
import csv
import io
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'csource/sm_loop_hosts'))
from compare import compare, native_driver, native_survey
from nlo_reference import seeds
from native_mg import survey_card, survey_diagnostics, verify_channel_set


class Matching(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.host = Path(folder.name)
        self.ref = self.host/'native'
        self.ref.mkdir()
        self.data = dict(status='available', legs=['G', 'G', 'A', 'A'], weight='loop squared',
                         incoming_count=2, widths=0, pdf=False, abs_cos_max=.8,
                         model={'alpha_s':.1}, energy_GeV=500, seed=400)
        (self.host/'inputs.json').write_text(json.dumps(self.data))
        self.set_reference(seed=401)
        (self.ref/'madloop_status.tsv').write_text(
            'madloop_calls\tstable\trescued\tstability_unknown\texceptional\n20\t19\t1\t0\t0\n')
        header = 'process\thost\tvalue_pb\terror_pb\tcalls\n'
        (self.host/'rates.tsv').write_text(header+'G G -> A A\tn_calchep\t1.03\t0.03\t200\n'
                                          'G G -> A A\tMadEvent\t1.00\t0.01\t430\n')
        (self.ref/'rates.tsv').write_text(header+'G G -> A A\tMG5_aMC\t1.00\t0.04\t300\n')

    def set_reference(self, **kw):
        data = dict(self.data, run_card={'nhel':0}, points=300, **kw)
        (self.ref/'inputs.json').write_text(json.dumps(data))

    def read(self):
        with contextlib.redirect_stdout(io.StringIO()):
            compare(self.host, self.ref)
        with (self.ref/'comparison.tsv').open() as f:
            return list(csv.DictReader(f, delimiter='\t'))

    def test_matched(self):
        a, b = self.read()
        self.assertTrue(math.isclose(float(a['pull']), .6))
        self.assertEqual(float(b['pull']), 0)
        self.set_reference(seed=400)
        self.assertEqual(self.read()[1]['pull'], '')

    def test_changed_conditions(self):
        for change in [dict(widths=1), dict(energy_GeV=400), dict(abs_cos_max=.81),
                       dict(model={'alpha_s':.11}), dict(pdf=True)]:
            self.set_reference(**change)
            with self.assertRaises(ValueError):
                self.read()

    def test_absent_or_invalid(self):
        p = self.ref/'rates.tsv'
        original = p.read_text()
        for content in ['', original*2, original.replace('1.00','nan'),
                        original.replace('MG5_aMC','MadEvent'), original.replace('300','0')]:
            p.write_text(content)
            with self.assertRaises(ValueError):
                self.read()

    def test_workers_keep_the_native_iterations_together(self):
        card = '# 4 = survey_splitting\n 42 = iseed\n'
        self.assertEqual(survey_card(card,1), card)
        parallel = card+'  0 = survey_splitting\n'
        self.assertEqual(survey_card(card,3), parallel)
        self.assertEqual(survey_card(parallel,8), parallel)
        self.assertEqual(survey_card('  4 = Survey_Splitting ! keep\n',2),
                         '  0 = Survey_Splitting ! keep\n')
        with self.assertRaises(ValueError):
            survey_card(parallel+' -1 = survey_splitting\n',2)
        with self.assertRaises(ValueError):
            survey_card(card,0)

    def test_parallel_native_channel_inventory(self):
        base = self.ref/'process'
        sub = base/'SubProcesses'
        for tag in ('P0/G1','P0/G3','P1/G1'):
            (sub/tag).mkdir(parents=True)
            (sub/tag/'results.dat').touch()
        (sub/'subproc.mg').write_text('P0\nP1\n')
        table = sub/'P0/symfact.dat'
        table.write_text('1 2\n2 -1\n3 1\n')
        (sub/'P1/symfact.dat').write_text('1 1\n')
        verify_channel_set(base)
        table.write_text('1 2\n2 1\n3 1\n')
        with self.assertRaisesRegex(RuntimeError,'P0/G2'):
            verify_channel_set(base)
        table.write_text('1 1\n1 1\n3 1\n')
        with self.assertRaisesRegex(RuntimeError,'Repeated'):
            verify_channel_set(base)
        table.write_text('1 2\n2 -1\n3 1\n')
        (sub/'P0/G3').rename(sub/'P0/G3_1')
        with self.assertRaisesRegex(RuntimeError,'G3_1'):
            verify_channel_set(base)

    def test_status(self):
        folder = self.ref/'process/SubProcesses/P0/G1'
        folder.mkdir(parents=True)
        result = folder/'results.dat'
        raw = ('1 0 0 200 0 3\n<n_evals>20</n_evals>\n'
               '<h_return_code>0,0,20,0,0</h_return_code>\n'
               '<u_return_code>0,17,0,0,0,0,0,0,0,3</u_return_code>')
        result.write_text(raw)
        survey_diagnostics(self.ref)
        record = (self.ref/'madloop_status.tsv').read_text().splitlines()[1].split()
        self.assertEqual(record[1:], ['200','3','20','0','20','0','0','3'])
        result.write_text(raw.replace('0,0,20,0,0','0,0,19,1,0'))
        survey_diagnostics(self.ref)
        with (self.ref/'madloop_status.tsv').open() as f:
            status, = csv.DictReader(f, delimiter='\t')
        self.assertEqual(status['rescued'], '1')
        result.write_text(raw.replace('0,0,20,0,0','0,0,19,0,1'))
        with self.assertRaises(RuntimeError):
            survey_diagnostics(self.ref)
        with self.assertRaises(ValueError):
            self.read()
        result.write_text(raw.replace('200 0 3','200 0 1'))
        with self.assertRaises(RuntimeError):
            survey_diagnostics(self.ref)

    def test_empty_native_mapping_is_not_a_zero(self):
        folder = self.ref/'process/SubProcesses/P0/G3'
        folder.mkdir(parents=True)
        result = folder/'results.dat'
        log = folder/'run1_app.log'
        log.write_text(" No points passed cuts!\n Loosen cuts or increase max_events\n")
        for text in ("", "0 0 0 0 0 0\n"):
            result.write_text(text)
            with self.assertRaisesRegex(RuntimeError,r'G3.*No points passed cuts!.*--points'):
                survey_diagnostics(self.ref)
        log.write_text("Unrelated interruption\n")
        with self.assertRaisesRegex(RuntimeError,"Incomplete native integration in .*results.dat"):
            survey_diagnostics(self.ref)

    def test_reference_seeds(self):
        args = SimpleNamespace(reference_seed=None, reference_real_seed=None)
        data = dict(provider='boson_pair')
        self.assertEqual(seeds(args,data,23),(23,32140))
        args.reference_seed, args.reference_real_seed = 0, 42
        self.assertEqual(seeds(args,data,23),(0,42))
        with self.assertRaises(ValueError):
            seeds(args,dict(provider='four_gluon'),23)
        args.reference_real_seed = -1
        with self.assertRaises(ValueError):
            seeds(args,data,23)

    def test_signed_radiative_rate(self):
        self.data.update(weight='NLO EW with radiation veto', radiation='massive subtraction',
                         maximum_radiated_fraction=.04, sampling='signed smooth')
        (self.host/'inputs.json').write_text(json.dumps(self.data))
        self.set_reference()
        path = self.host/'rates.tsv'
        path.write_text(path.read_text().replace('\t1.03\t','\t-1.03\t').replace('\t1.00\t','\t-1.00\t'))
        native = self.ref/'rates.tsv'
        native.write_text('value_pb\terror_pb\tangles\treal_per_angle\tseed\n-1.0\t.04\t16\t1024\t133\n')
        self.assertAlmostEqual(float(self.read()[0]['pull']), -.6)
        self.set_reference(maximum_radiated_fraction=.05)
        with self.assertRaises(ValueError):
            self.read()
        self.set_reference()
        native.write_text(native.read_text().replace('1024','0'))
        with self.assertRaises(ValueError):
            self.read()

    def test_native_workers_require_loop_induced_scattering(self):
        args = SimpleNamespace(output=self.host,native_workers=2)
        for data in (dict(self.data, incoming_count=1, legs=['h','A','A']),
                     dict(self.data, legs=['A','A','b','B'], weight='NLO QCD',
                          radiation='massive subtraction', sampling='signed smooth')):
            with self.assertRaisesRegex(ValueError,'--native-workers'):
                native_survey(args,data)

    def test_no_born_only(self):
        with self.assertRaises(ValueError):
            native_driver(dict(self.data, weight='Born + 2 Re(Born* virtual)'))

    def test_quark_measurement_requires_matched_reference(self):
        data = dict(self.data, legs=['A','A','b','B'], weight='NLO QCD',
                    radiation='massive subtraction', sampling='signed smooth')
        self.assertEqual(native_driver(data),'nlo_reference.py')
        for key in ('tagged_jets','dressed_veto','resolved_jets','central_tags','qcd_only'):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError,'veto reference'):
                native_driver({**data, key: True})


if __name__ == '__main__':
    unittest.main()
