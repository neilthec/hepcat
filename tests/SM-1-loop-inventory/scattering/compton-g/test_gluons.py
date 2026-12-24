"""Physical transfer directions, color averaging and nonabelian pole tests."""
from itertools import chain
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
from order import TASKS,annihilation,labels,colors,spins
from terms import A,variations


class GTransfers(unittest.TestCase):
    def test_complete(self):
        cases=list(chain.from_iterable(TASKS))
        self.assertEqual(len(set(cases)),138)
        self.assertEqual(sum(map(annihilation,cases)),30)
        self.assertEqual(len({(annihilation(legs),*labels(legs)) for legs in cases}),138)
        for legs in cases:
            if not annihilation(legs):
                self.assertIn(legs[2:]+legs[:2],cases)

    def test_gluon_reversal(self):
        for i in (0,4,10,28,32,34):
            legs=TASKS[i][-1]
            h=next(spins(legs))
            inv=legs[2:]+legs[:2]
            x=variations(legs,500.,.4,h)
            y=variations(inv,500.,.4,h[2:]+h[:2])
            self.assertTrue(math.isclose(colors(legs)*x[0],colors(inv)*y[0],rel_tol=1.e-12))

    def test_ward_and_pole(self):
        for i in (0,12,24,27,28,29,36,42,44,45):
            legs=TASKS[i][-1]
            h=next(spins(legs))
            B,local,poles,rational,ward=variations(legs,500.,.4,h,missing=1.)
            _,change,doubled,_,_=variations(legs,500.,.4,h,scale=2)
            self.assertGreater(B,0.)
            self.assertLess(ward,1.e-14*B)
            count=legs.count('G')
            self.assertEqual(bool(rational),count==2)
            self.assertAlmostEqual(poles[1][0]/B,-6*float(A)*count)
            self.assertEqual(poles[0][0],0.)
            for (d,p),(_,q) in zip(poles,doubled):
                self.assertLess(abs(q-p-d*math.log(4)),1.e-12*B)
            for j,((p,c),(q,d)) in enumerate(zip(local,change)):
                self.assertEqual(p,q)
                beta=7*float(A)*count*B if j else 0.
                self.assertLess(abs(d-c-math.log(4)*(p+beta)),1.e-12*max(B,abs(c)))


if __name__=='__main__':
    unittest.main()
