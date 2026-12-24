"""Check both directions and both charges of the W scattering grid."""
from itertools import chain
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
from order import TASKS,channels,fields_w,spins,initial
from terms import variations,masses
import runpy
callback=runpy.run_path(str(Path(__file__).resolve().parent/'virtual.py'))
v=callback['ml'].v


class WTransfers(unittest.TestCase):
    def test_complete(self):
        cases=list(chain.from_iterable(TASKS))
        self.assertEqual(len(cases),192)
        self.assertEqual(len(set(cases)),192)
        self.assertEqual(set(cases),set(channels()))
        for i,task in enumerate(TASKS):
            self.assertEqual(len(task),3)
            self.assertEqual(list(fields_w(i)),[(a+'_'+b,f) for a,f,b,g in task])
            for legs in task:
                self.assertEqual(initial(legs),len({h[:2] for h in spins(legs)}))
                self.assertIn(legs[2:]+legs[:2],cases)
                for h in spins(legs):
                    for j in (1,3):
                        if legs[j][0].lower()=='n':
                            self.assertEqual(h[j],1 if legs[j][0]=='N' else -1)

    def test_host_inputs(self):
        card=v.physical.inputs()
        params=dict(mw=card['MW'],mz=card['MZ'],mh=card['MH'],scale=card['MU_R'],
                    alpha=1/card['aEWM1'],alpha_s=v.GS**2/(4*math.pi),
                    fermions=[card[k] for k in 'MT MB MC MS MU MD Me MM MTA'.split()])
        for i,task in enumerate(TASKS):
            for legs in task:
                data=dict(provider='boson_transfer',channel=legs[0]+'_'+legs[2],
                          incoming_count=2,real_gluon=legs[1].lower() in 'udcstb',
                          legs=list(legs),model=params,masses=list(map(float,masses(legs))),
                          widths=0,pdf=False)
                self.assertEqual(callback['project'](data),i)
                callback['direct_sampler'].model(data,v)
                with self.assertRaises(ValueError):
                    callback['direct_sampler'].model(dict(data,widths=1),v)
                for overrides in (dict(channel='A_A'),dict(real_gluon=not data['real_gluon']),
                                  dict(legs=[*legs[:3],legs[3].swapcase()])):
                    with self.assertRaises(ValueError):
                        callback['project'](dict(data,**overrides))

    def test_reverse(self):
        for i in (0,2,4,6,8,10,16,20,32,50,58):
            legs=TASKS[i][-1]
            h=next(spins(legs))
            x=variations(legs,500.,.4,h)
            y=variations(legs[2:]+legs[:2],500.,.4,h[2:]+h[:2])
            self.assertTrue(math.isclose(x[0],y[0],rel_tol=1.e-12))
            for a,b in zip(x[2],y[2]):
                self.assertLess(abs(a-b),1.e-12*x[0])

    def test_doublet_scale(self):
        for i in (12,13,14,15,28,29,30,31):
            legs=TASKS[i][-1]
            h=next(spins(legs))
            B,local,poles=variations(legs,500.,.4,h)
            _,change,doubled=variations(legs,500.,.4,h,2)
            self.assertEqual(poles,doubled)
            for (p,c),(q,d) in zip(local,change):
                self.assertEqual(p,q)
                self.assertLess(abs(d-c-math.log(4)*p),1.e-12*max(B,abs(c)))


if __name__=='__main__':
    unittest.main()
