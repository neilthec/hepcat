"""Lightweight checks of crossing, spin averages and independent W pole signs."""
from collections import Counter
from itertools import chain
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))

from beams import TASKS,group,initial,process,spins
from terms import direction,variations
import virtual


def manifest(legs):
    card=virtual.ml.physical.inputs()
    model=dict(mw=card['MW'],mz=card['MZ'],mh=card['MH'],scale=card['MU_R'],
               alpha=1/card['aEWM1'],alpha_s=virtual.ml.qp.GS**2/(4*math.pi),
               fermions=[card[k] for k in 'MT MB MC MS MU MD Me MM MTA'.split()])
    def mass(f):
        return 0. if f[0].lower()=='n' else card[virtual.ml.qp.MASS[f.lower()]]
    return dict(provider='weak_transfer',incoming_count=2,channel=legs[0],legs=list(legs),
                real_gluon=group(legs)>0,model=model,masses=list(map(mass,legs)),
                widths=0,pdf=False)


class Transfer(unittest.TestCase):
    def test_all_orderings(self):
        cases=list(chain.from_iterable(TASKS))
        self.assertEqual(len(set(cases)),120)
        self.assertEqual(Counter(map(group,cases)),{0:24,1:72,2:24})
        self.assertEqual(len(set(process(i) for i in range(24))),24)
        for i,batch in enumerate(TASKS):
            for legs in batch:
                self.assertEqual(virtual.project(manifest(legs)),(i,legs))
                helicities=list(spins(legs))
                self.assertEqual(len(helicities),(4,8,16)[group(legs)])
                self.assertEqual(len({h[:2] for h in helicities}),initial(legs))
                self.assertEqual(set(direction(legs)),set(range(4)))
                # The selected incoming and outgoing labels must still
                # belong to the same doublet after exchanging generations.
                for q,f in zip(legs[:2],legs[2:]):
                    self.assertEqual(q[0].isupper(),f[0].isupper())

    def test_refuse_wrong_inputs(self):
        x=manifest(TASKS[8][0])
        for overrides in (dict(provider='neutral_transfer'),dict(widths=1),
                          dict(masses=[0.,0.,0.,0.]),dict(legs=x['legs'][::-1]),
                          dict(real_gluon=False),dict(channel='e')):
            with self.assertRaises(ValueError):
                virtual.project(dict(x,**overrides))

    def test_generation_and_scale(self):
        for i in (0,8,16):
            legs=TASKS[i][-1]
            h=next(spins(legs))
            B,local,poles=variations(legs,500.,.4,h,1)
            _,next_scale,next_poles=variations(legs,500.,.4,h,2)
            self.assertGreater(B,0.)
            self.assertEqual(poles,next_poles)
            for (p,c),(q,d) in zip(local,next_scale):
                self.assertEqual(p,q)
                self.assertLess(abs(d-c-math.log(4)*p),1.e-12*B)
            self.assertEqual(poles[1]==0,i==0)
            self.assertEqual(local[1][0]==0,i==0)


if __name__=='__main__':
    unittest.main()
