"""Independent beam, charge, and pole checks before sampling a veto rate."""
from pathlib import Path
from types import SimpleNamespace
import math
import runpy
import sys
import unittest

import numpy as np
from order import TASKS,spins
from terms import variations,coordinates

HERE=Path(__file__).resolve().parent
callback=runpy.run_path(str(HERE/'virtual.py'))
CHECKS=HERE.parents[2]/'checks'
sys.path.insert(0,str(CHECKS))
import sm_gluon_reference as subtraction
real=SimpleNamespace(**runpy.run_path(str(CHECKS/'sm-radiation-reference.py')))
v=callback['ml'].v


def inputs(legs):
    card=v.physical.inputs()
    params=dict(mw=card['MW'],mz=card['MZ'],mh=card['MH'],scale=card['MU_R'],
                alpha=1/card['aEWM1'],alpha_s=v.GS**2/(4*math.pi),
                fermions=[card[k] for k in 'MT MB MC MS MU MD Me MM MTA'.split()])
    m=coordinates(legs,500.,.4)[0]
    def charge(q):
        if q in ('W+','W-'):
            return 3 if q=='W+' else -3
        if q in ('A','G','Z','h'):
            return 0
        return (2 if q.lower() in 'uct' else -1)*(-1 if q.isupper() else 1)
    charges=[charge(q)*(-1 if i<2 else 1) for i,q in enumerate(legs)]
    return dict(outgoing_charge_thirds=charges,provider='gluon_quark',channel=legs[0]+'_'+legs[2],real_gluon=True,
                legs=list(legs),energy_GeV=500.,maximum_radiated_fraction=.04,
                masses=list(map(float,m)),model=params,incoming_count=2,widths=0,pdf=False)


class BeamSurvey(unittest.TestCase):
    def test_external_legs(self):
        accepted=0
        for i,group in enumerate(TASKS):
            for legs in group:
                data=inputs(legs)
                if legs[0]=='G' and legs[2]!='G':
                    accepted+=1
                    self.assertEqual(callback['project'](data),(i,legs))
                    callback['direct_sampler'].model(data,v)
                    with self.assertRaises(ValueError):
                        callback['project'](dict(data,channel='GG'))
                else:
                    with self.assertRaises(ValueError):
                        callback['project'](data)
        self.assertEqual(accepted,48)

    def test_unresolved_poles(self):
        for slot in (0,5,8,29,31,33,35):
            for legs in TASKS[slot]:
                if legs[0]!='G':
                    continue
                data=inputs(legs)
                E,p=real.born(data,.4)
                h=next(spins(legs))
                B,_,(ew,qcd),_,_=variations(legs,500.,.4,h)
                self.assertGreater(B,0.)
                vals=callback['projection']([B,0,0,0,0,qcd[1].real,0,0,0,qcd[0],0])
                keys='born ew_single ew_finite qcd_single qcd_finite qcd_double'.split()
                keys.extend('color12 color13 color14 color23 color24 color34'.split())
                row=dict(zip(keys,vals))
                self.assertEqual(sum(data['outgoing_charge_thirds']),0)
                soft,_=real.massive_soft(data,list(real.weights(data,row,'A')),E,p)
                self.assertLess(abs(soft+ew[1].real),1.e-10*B)
                ir,finite=subtraction.integrated(data,row,E,p,real)
                self.assertLess(abs(ir+qcd[1].real),1.e-10*B)
                self.assertTrue(math.isfinite(finite))
                # Stub matrix elements only to exercise all sampling axes.
                mock=SimpleNamespace(sample_mg=lambda proj,P:np.full(len(P),B),
                                     weights=real.weights)
                x=subtraction.remainder(data,row,E,p,None,None,np.random.default_rng(42),16,mock)
                self.assertTrue(math.isfinite(x))


if __name__=='__main__':
    unittest.main()
