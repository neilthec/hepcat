"""Keep the physical beams, spin populations, and color average distinct."""
import math
from pathlib import Path
import runpy
import unittest

from types import SimpleNamespace
from order import channels,TASKS,GRID,spins
from terms import variations
from currents import variation


HERE=Path(__file__).resolve().parent
# The native FKS harness loads an unrelated compare module during discovery.
compare=SimpleNamespace(**runpy.run_path(str(HERE/'compare.py')))
callback=runpy.run_path(str(HERE/'virtual.py'))


class QuarkAnnihilations(unittest.TestCase):
    def test_survey(self):
        cases=[legs for group in TASKS for legs in group]
        self.assertEqual(len(cases),36)
        self.assertEqual(len(set(cases)),36)
        self.assertEqual(set(cases),set(channels()))
        for slot,group in enumerate(TASKS):
            self.assertEqual(len(group),9)
            for legs in group:
                data=dict(provider='quark_leptons',legs=list(legs),channel=legs[0],real_gluon=True)
                self.assertEqual(callback['project'](data),(slot,legs))
                self.assertEqual(len(set(spins(legs))),4 if slot%2 else 16)
                for overrides in (dict(channel=legs[2]),dict(real_gluon=False),
                                  dict(legs=legs[2:]+legs[:2])):
                    with self.assertRaises(ValueError):
                        callback['project'](dict(data,**overrides))

    def test_reversed_current(self):
        for legs in (('u','U','e','E'),('b','B','l','L'),('t','T','m','M')):
            for h in spins(legs):
                born,local,_=variations(legs,500.,.4,h)
                reverse,ew,_=variation(legs[2],legs[0],500.,.4,h[2:]+h[:2])
                self.assertTrue(math.isclose(9*born,reverse,rel_tol=1.e-12))
                p,c=local[0]
                self.assertLessEqual(abs(p*9-float(ew.uv+ew.ir)),1.e-10*reverse)
                self.assertLessEqual(abs(c.real*9-float(ew.finite)),1.e-10*reverse)

    def test_spin_coverage(self):
        legs=TASKS[1][0]
        rows=[]
        for point in GRID:
            for k in (1,2):
                for h in [*spins(legs),('',)*4]:
                    rows.append([legs[0],legs[2],*point,compare.MZ*k,*h,1.,*([0.]*8)])
        self.assertEqual(len(compare.table(legs,rows)),20)
        for bad in (rows[1:],rows+[rows[0]],[[*rows[0][:-1],float('nan')],*rows[1:]],
                    [[*rows[0][:9],.5,*rows[0][10:]],*rows[1:]]):
            with self.assertRaises(ValueError):
                compare.table(legs,bad)


if __name__=='__main__':
    unittest.main()
