"""Test angular sampling and uncertainties without compiling MadLoop."""
import csv
import json
import math
from pathlib import Path
import unittest

from compare import paired_estimate
from integrate import grid

HERE = Path(__file__).resolve().parent


class JetMeasurements(unittest.TestCase):
    def test_slicing_controls(self):
        with (HERE/'jet-scan.tsv').open() as f:
            records = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(len(records),24)
        selections, grids = {}, {}
        for row in records:
            key = tuple(row[k] for k in ('measure','pt_GeV','second_fraction','R'))
            selections.setdefault(key,set()).add((float(row['delta_s']),float(row['delta_c'])))
            n = {'count':2, 'dijet':1}[row['measure']]
            terms = tuple(float(row[k])/n for k in ('born_pb','virtual_pb','virtual_error_pb'))
            reference = grids.setdefault(row['pt_GeV'],terms)
            for x,y in zip(terms,reference):
                self.assertTrue(math.isclose(x,y,rel_tol=1.e-11))
            result = math.fsum(float(row[k]) for k in ('born_pb','virtual_pb','unresolved_pb','hard_pb'))
            self.assertAlmostEqual(result,float(row['rate_pb']),delta=2.e-7)
            error = math.hypot(float(row['virtual_error_pb']),float(row['error_pb']))
            self.assertAlmostEqual(error,float(row['total_error_pb']),delta=1.e-9)
        self.assertEqual(len(selections),6)
        for choices in selections.values():
            self.assertEqual(choices,{(.001,1.e-6),(.0005,1.e-6),(.001,5.e-7),(.0005,2.5e-7)})

    def test_asymmetric_reference(self):
        record = json.loads((HERE/'asymmetric-diagnostics.json').read_text())
        real, virtual = record['real'], record['virtual']
        factor = 389379338.*math.sqrt(.84)/(32*math.pi*500**2)
        result = factor * (virtual['mean']+real['born']+real['hard']+real['unresolved'])
        error = factor * math.hypot(real['error'],virtual['error'])
        self.assertLess(virtual['max_error_over_B'],2.e-8)
        self.assertLess(real['max_real_relative'],1.e-6)
        self.assertTrue(0<real['accepted']<=real['draws'])
        with (HERE/'asymmetric.tsv').open() as f:
            rows = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(sorted(r['host'] for r in rows),['MadEvent','n_calchep'])
        for row in rows:
            self.assertAlmostEqual(result,float(row['native_mg']),delta=1.e-8)
            self.assertAlmostEqual(error,float(row['native_error']),delta=1.e-8)
            pull = (float(row['spinas'])-result)/math.hypot(float(row['error']),error)
            self.assertAlmostEqual(pull,float(row['pull']),delta=1.e-9)
            self.assertLess(abs(pull),3)


class AngularSampling(unittest.TestCase):
    def test_grid(self):
        cut = .8
        points = list(grid(500.,cut,64,27364))
        self.assertEqual(len(set(points)),64)
        self.assertEqual(points,list(grid(500.,cut,64,27364)))
        for i,(energy,z) in enumerate(points):
            self.assertEqual(energy,500.)
            self.assertLess(z,cut)
            self.assertEqual(math.floor(32*z/(1-z)*(1-cut)/cut),i//2)

    def test_only_within_stratum_variation_contributes(self):
        self.assertEqual(paired_estimate([3.,3.,101.,101.]),(52.,0.))
        mean,error = paired_estimate([0.,3.,10.,14.])
        self.assertEqual(mean,27./4)
        self.assertAlmostEqual(error,5./4)

    def test_incomplete_pairs(self):
        with self.assertRaises(ValueError):
            list(grid(500.,.8,5,27364))
        for seq in ([],[1.,2.,3.],[1.,math.nan]):
            with self.assertRaises(ValueError):
                paired_estimate(seq)


if __name__=='__main__':
    unittest.main()
