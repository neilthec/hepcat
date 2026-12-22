"""Test angular sampling and uncertainties without compiling MadLoop."""
import math
import unittest

from compare import paired_estimate
from integrate import grid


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
