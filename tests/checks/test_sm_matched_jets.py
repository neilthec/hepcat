"""Check the archived evidence without treating it as a new generator run."""
import math
from pathlib import Path
import runpy
import unittest

INVENTORY = Path(__file__).resolve().parents[1]/'SM-1-loop-inventory'
NATIVE = INVENTORY/'native-top'
CHECK = runpy.run_path(str(NATIVE/'compare-jets.py'))
read = CHECK['read']


class MatchedJets(unittest.TestCase):
    def test_signed_totals_and_separators(self):
        refs = {r['flavour']:r for r in read(NATIVE/'native.tsv')}
        rows = read(NATIVE/'comparison.tsv')
        self.assertEqual(set(refs),set('udscbt'))
        self.assertEqual(len(rows),12)
        for q,ref in refs.items():
            CHECK['reference'](NATIVE,q,ref)
            pair = [r for r in rows if r['flavour']==q]
            self.assertEqual([r['separator_GeV'] for r in pair],['10','20'])
            for row in pair:
                self.assertEqual(row['reference'],ref['variant'])
                self.assertEqual(float(row['mg_pb']),float(ref['signed_pb']))
                self.assertEqual(float(row['mg_error_pb']),float(ref['error_pb']))
                self.assertGreater(float(row['shared_error_pb']),0)
                for h in CHECK['HOSTS']:
                    err = float(row[h+'_error_pb'])
                    self.assertGreaterEqual(err,float(row['shared_error_pb']))
                    pull = (float(row[h+'_pb'])-float(row['mg_pb']))/math.hypot(
                        err,float(row['mg_error_pb']))
                    self.assertAlmostEqual(pull,float(row[h+'_pull']))
                    self.assertLess(abs(pull),4)
            a,b = pair
            for key in ('seed','jet_seed'):
                self.assertNotEqual(a[key],b[key])
            for h in CHECK['HOSTS']:
                delta = float(b[h+'_pb'])-float(a[h+'_pb'])
                err = math.hypot(float(a[h+'_error_pb']),float(b[h+'_error_pb']))
                self.assertAlmostEqual(delta/err,float(a[h+'_separator_pull']))
                self.assertLess(abs(delta/err),4)

    def test_wrong_charge_and_unverified_replay(self):
        row = next(r for r in read(NATIVE/'native.tsv') if r['flavour']=='b')
        with self.assertRaises(ValueError):
            CHECK['reference'](NATIVE,'b',dict(row,ufo_field='c'))
        with self.assertRaises(ValueError):
            CHECK['reference'](NATIVE,'b',dict(row,variant='resolved',stock_pole_pass='0'))

    def test_matched_order_change(self):
        rows = read(NATIVE/'veto-change.tsv')
        self.assertEqual(len(rows),12)
        for q in 'udscbt':
            a,b = [r for r in rows if r['flavour']==q]
            self.assertEqual([a['angles'],b['angles']],['64','512'])
            for key in ('seed','angle_seed','jet_seed'):
                self.assertNotEqual(a[key],b[key])
            for r in (a,b):
                self.assertAlmostEqual(float(r['veto_pb'])+float(r['change_pb']),float(r['tagged_pb']))
                err = math.hypot(float(r['veto_error_pb']),float(r['change_error_pb']))
                self.assertAlmostEqual(err,float(r['tagged_error_pb']))
                self.assertGreater(float(r['born_pb']),0.)

    def test_coupling_orders(self):
        rows = read(INVENTORY/'jet-orders.tsv')
        self.assertEqual(len({r['process'] for r in rows}),12)
        seen = set()
        for r in rows:
            key = r['process'],r['angle_seed'],r['jet_seed']
            self.assertNotIn(key,seen)
            seen.add(key)
            self.assertGreater(float(r['born_pb']),0.)
            self.assertGreater(float(r['shared_error_pb']),0.)
            self.assertGreaterEqual(float(r['sum_error_pb']),float(r['shared_error_pb']))
            self.assertEqual(int(r['points'])%2,0)
            for a,b,c in [('born','qcd_change','born_qcd'),('born_qcd','ew_change','sum')]:
                self.assertTrue(math.isclose(float(r[a+'_pb'])+float(r[b+'_pb']),float(r[c+'_pb']),
                                             abs_tol=1.e-12*float(r['born_pb'])))

    def test_common_increment(self):
        for mode in ('resolved','dressed','central'):
            rows = read(INVENTORY/(mode+'-rates.tsv'))
            self.assertEqual(len({row['index'] for row in rows}),135)
            for row in rows:
                self.assertGreaterEqual(float(row['increment_pb']),0)
                for h in (*CHECK['HOSTS'],'mg'):
                    total = float(row[h+'_veto_pb'])+float(row['increment_pb'])
                    err = math.hypot(float(row[h+'_veto_error_pb']),float(row['increment_error_pb']))
                    self.assertAlmostEqual(total,float(row[h+'_plus_spinas_pb']))
                    self.assertAlmostEqual(err,float(row[h+'_plus_spinas_error_pb']))

    def test_independent_top_grid_refinements(self):
        rows = read(INVENTORY/'jet-top-convergence.tsv')
        initial = next(x for x in read(INVENTORY/'resolved-rates.tsv') if x['index']=='42')
        self.assertEqual(initial['process'],'A h -> t T')
        self.assertEqual([int(r['angles']) for r in rows],[16,128,256])
        self.assertEqual(float(rows[0]['mg_pb']),float(initial['mg_veto_pb']))
        for key in ('real_seed','angle_seed'):
            self.assertEqual(len({r[key] for r in rows}),3)
        for r in rows:
            for field in ('increment_pb','increment_error_pb'):
                self.assertEqual(r[field],initial[field])
            self.assertAlmostEqual(float(r['mg_pb'])+float(r['increment_pb']),
                                   float(r['mg_plus_spinas_pb']))
            self.assertAlmostEqual(math.hypot(float(r['mg_error_pb']),float(r['increment_error_pb'])),
                                   float(r['mg_plus_spinas_error_pb']))
        # The hard piece is identical, so only the veto errors enter here.
        a,b = rows[1:]
        self.assertLess(abs(float(a['mg_pb'])-float(b['mg_pb'])),
                        4*math.hypot(float(a['mg_error_pb']),float(b['mg_error_pb'])))
        own, = [r for r in read(INVENTORY/'jet-orders.tsv')
                if r['process']==initial['process'] and r['points']=='512']
        self.assertNotEqual(own['jet_seed'],initial['seed'])
        self.assertLess(abs(float(own['sum_pb'])-float(b['mg_plus_spinas_pb'])),
                        4*math.hypot(float(own['sum_error_pb']),float(b['mg_plus_spinas_error_pb'])))


if __name__=='__main__':
    unittest.main()
