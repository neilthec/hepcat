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

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'csource/sm_loop_hosts'))
from compare import compare, native_driver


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

    def test_no_born_only(self):
        with self.assertRaises(ValueError):
            native_driver(dict(self.data, weight='Born + 2 Re(Born* virtual)'))


if __name__ == '__main__':
    unittest.main()
