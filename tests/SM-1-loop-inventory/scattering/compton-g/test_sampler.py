"""Independent beam, charge, and pole checks before sampling a veto rate."""
from pathlib import Path
from types import SimpleNamespace
import math
import runpy
import sys
import unittest

import numpy as np
from order import TASKS,spins,annihilation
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
    meta={}
    channel=legs[0]+'_'+legs[2]
    if annihilation(legs):
        src=[{'W+':'W-','W-':'W+'}.get(t,t) for t in legs[2:]]
        channel=''.join(src)
        meta['boson_inverse']=dict(source=src+[t.swapcase() for t in legs[:2]],indices=[2,3,0,1])
    return dict(**meta,outgoing_charge_thirds=charges,provider='gluon_quark',channel=channel,real_gluon=True,
                final_gluon='G' in legs[2:],soft_slicing=.001,collinear_slicing=1.e-6,
                tag_pt_GeV=10.,minimum_transfer_GeV=10.,jet_radius=.4,abs_cos_max=.8,
                legs=list(legs),energy_GeV=500.,maximum_radiated_fraction=.04,
                masses=list(map(float,m)),model=params,incoming_count=2,widths=0,pdf=False)


class BeamSurvey(unittest.TestCase):
    def test_external_legs(self):
        accepted=0
        for i,group in enumerate(TASKS):
            for legs in group:
                data=inputs(legs)
                accepted+=1
                self.assertEqual(callback['project'](data),(i,legs))
                callback['direct_sampler'].model(data,v)
                with self.assertRaises(ValueError):
                    callback['project'](dict(data,channel='invalid'))
                with self.assertRaises(ValueError):
                    callback['project'](dict(data,final_gluon=not data['final_gluon']))
        self.assertEqual(accepted,138)

    def test_requested_annihilation_order(self):
        for slot in range(36,46):
            original=TASKS[slot][0]
            for a,b in ((0,1),(1,0),(1,1)):
                data=inputs(original)
                axes=(a,1-a,2+b,3-b)
                data['legs']=[original[i] for i in axes]
                data['boson_inverse']['indices']=[2+a,3-a,b,1-b]
                i,legs=callback['project'](data)
                self.assertEqual(i,slot)
                j,ordered,back,sign=callback['ordering'](legs)
                self.assertEqual((j,ordered),(slot,original))
                self.assertEqual(tuple(legs[k] for k in back),original)
                if original[2]!=original[3]:
                    self.assertEqual(sign,(-1)**(a+b))

    def test_unresolved_poles(self):
        for group in TASKS:
            for legs in group:
                data=inputs(legs)
                E,p=real.born(data,.4)
                values=[variations(legs,500.,.4,h) for h in spins(legs)]
                count=len({h[:2] for h in spins(legs)})
                B=sum(x[0] for x in values)/count
                ew=sum(x[2][0][1].real for x in values)/count
                double=sum(x[2][1][0] for x in values)/count
                single=sum(x[2][1][1].real for x in values)/count
                self.assertGreater(B,0.)
                vals=callback['projection'](legs,(500.,.4),[B,0,0,0,0,single,0,0,0,double,0])
                keys='born ew_single ew_finite qcd_single qcd_finite qcd_double'.split()
                keys.extend('color12 color13 color14 color23 color24 color34'.split())
                row=dict(zip(keys,vals))
                self.assertEqual(sum(data['outgoing_charge_thirds']),0)
                soft,_=real.massive_soft(data,list(real.weights(data,row,'A')),E,p)
                self.assertLess(abs(soft+ew),1.e-10*B)
                ir,finite=subtraction.integrated(data,row,E,p,real)
                self.assertLess(abs(ir+single),1.e-10*B)
                self.assertTrue(math.isfinite(finite))
                if data['final_gluon']:
                    continue
                # Stub matrix elements only to exercise all sampling axes.
                mock=SimpleNamespace(sample_mg=lambda proj,P:np.full(len(P),B),
                                     weights=real.weights)
                x=subtraction.remainder(data,row,E,p,None,None,np.random.default_rng(42),16,mock)
                self.assertTrue(math.isfinite(x))


if __name__=='__main__':
    unittest.main()
