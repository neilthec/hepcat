"""Independent anti-kT measurement and normalization controls."""
import csv
import math
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import numpy as np

from test_sampler import inputs,real,TASKS
import sm_gluon_jets_reference as jets
from sm_measurement import transfer_interval,check_transfers


def unit_matrix(folder,p):
    if np.max(abs(p[:,:2].sum(axis=1)-p[:,2:].sum(axis=1)))>1.e-9:
        raise ValueError('Recoil failed')
    return np.ones(len(p))


unit=SimpleNamespace(born=real.born,sample_mg=unit_matrix,momentum=real.momentum)


class JetReference(unittest.TestCase):
    def test_axes(self):
        parts=[(np.array([64.,64.,0.,0.]),False),
               (np.array([12.,11.9,0.,1.]),True),
               (np.array([90.,-90.,0.,0.]),False)]
        out=jets.cluster(parts,.4)
        self.assertEqual(len(out),2)
        self.assertEqual(sum(t for p,t in out),1)
        np.testing.assert_array_equal(sum(p for p,t in out),sum(p for p,t in parts))
        self.assertLess(abs(jets.angle(*[p for p,t in out])),.01)
        self.assertEqual(len(jets.cluster(parts,.05)),3)

    def test_crossed_pole(self):
        data=inputs(('Z','u','G','u'))
        E,p=real.born(data,0.)
        mass,m=data['masses'][:2]
        # Jet clustering alone would retain this exact quark pole.
        Q=data['energy_GeV']
        e=mass**2/(2*E[0])
        k=math.sqrt(e*e-m*m)
        x=(Q*Q-2*Q*e+m*m)/(2*(Q-e+k*math.cos(.1)))
        P=np.array([[E[i],*p[i]] for i in (0,1)]+
                   [[0.,0.,0.,0.],[e,k,0.,0.],[x,x*math.cos(.1),0.,x*math.sin(.1)]])
        P[2]=P[0]+P[1]-P[3]-P[4]
        self.assertLess(abs(jets.mass_squared(P[2])),1.e-9)
        self.assertLess(abs(jets.mass_squared(P[0]-P[3])-m*m),1.e-9)
        self.assertEqual(len(jets.cluster([(p,i==3) for i,p in enumerate(P) if i>1],.4)),2)
        # A transfer just below zero passes the sign selection but
        # remains arbitrarily close to the crossed pole.
        e=(mass**2+m*m+25.)/(2*E[0])
        k=math.sqrt(e*e-m*m)
        x=(Q*Q-2*Q*e+m*m)/(2*(Q-e+k*math.cos(.1)))
        P[3]=[e,k,0.,0.]
        P[4]=[x,x*math.cos(.1),0.,x*math.sin(.1)]
        P[2]=P[0]+P[1]-P[3]-P[4]
        self.assertAlmostEqual(jets.mass_squared(P[0]-P[3]),-25.)
        self.assertTrue(jets.accepts(dict(data,minimum_transfer_GeV=0.),P))
        self.assertFalse(jets.accepts(data,P))

    def test_photon_veto(self):
        count=0
        for group in TASKS:
            for legs in group:
                if 'G' not in legs[2:]:
                    continue
                data=inputs(legs)
                m=data['masses']
                check_transfers(500.,.8,.04,m)
                for i in (0,1):
                    for j in (2,3):
                        labels={legs[i],legs[j]}
                        if (labels.intersection(('W+','W-','Z','h')) and
                                any(map(jets.quark,labels))):
                            high=transfer_interval(500.,.8,.04,m[i],m[1-i],m[j],m[5-j])[1]
                            self.assertLess(high,-data['minimum_transfer_GeV']**2)
                            count+=1
        self.assertEqual(count,72)

    def test_symmetric_phase_space(self):
        # Unit matrix element with three massless daughters. In variables
        # y_i=1-x_i the allowed simplex has y_i>dc and y_i<1-ds.
        data=inputs(('u','U','G','G'))
        ds,dc=.1,.01
        data.update(soft_slicing=ds,collinear_slicing=dc,tag_pt_GeV=0.,jet_radius=.001,
                    abs_cos_max=1.)
        area=((1-3*dc)**2-3*(ds-2*dc)**2)/2
        expected=(data['energy_GeV']/(4*math.pi))**2*area/3
        # Remove only the measurement to isolate phase-space normalization.
        with patch.object(jets,'accepts',return_value=True):
            sample=jets.hard(data,None,16000,np.random.default_rng(817),unit)
        self.assertLess(abs(sample/expected-1),.05)

    def test_gluon_slice_and_photon_veto_are_independent(self):
        data=inputs(('G','u','G','u'))
        E,p=real.born(data,-.78)
        row=dict(born=1.,color12=-1.5,color13=-1.5,color14=0.,color23=0.,
                 color24=1/6,color34=-1.5,qcd_double=-3*data['model']['alpha_s']/math.pi)
        def qcd(d,w):
            return np.array(jets.beam.integrated(d,dict(row,color24=w),E,p,real))
        # Pure QCD cannot depend on the independent photon selection.
        total=qcd(data,row['color24'])
        np.testing.assert_array_equal(total,qcd(dict(data,maximum_radiated_fraction=.02),row['color24']))
        self.assertEqual(data['maximum_radiated_fraction'],.04)
        # Isolate the massive pair. The finite shift is fixed by its
        # own simple pole when the gluon slice moves by a factor two.
        pair=total-qcd(data,0.)
        varied=dict(data,soft_slicing=2*data['soft_slicing'])
        alt=qcd(varied,row['color24'])-qcd(varied,0.)
        self.assertAlmostEqual(alt[0],pair[0])
        self.assertAlmostEqual(alt[1]-pair[1],-2*pair[0]*math.log(2))

    def test_software_pipeline(self):
        # A unit Born weight and stub radiators check CSV assembly and
        # rejection of inconsistent poles. This is not an MG validation.
        data=inputs(('G','u','G','u'))
        mock=SimpleNamespace(born=real.born,momentum=real.momentum,
                             sample_mg=unit_matrix,build_tree=lambda *args:None,
                             remainder=lambda *args:0.,weights=real.weights,
                             massive_soft=real.massive_soft,nodes=real.nodes,gw=real.gw)
        rows=[]
        for z in (-.4,.4):
            Q=data['energy_GeV']
            row=dict(energy=Q,cosine=z,mu=data['model']['scale'],born=1.,
                     ew_finite=0.,qcd_finite=0.,color12=-1.5,color13=-1.5,
                     color14=0.,color23=0.,color24=1/6,color34=-1.5,
                     qcd_double=-3*data['model']['alpha_s']/math.pi)
            E,p=real.born(data,z)
            row['ew_single']=-real.massive_soft(data,list(real.weights(data,row,'A')),E,p)[0]
            row['qcd_single']=-jets.beam.integrated(data,row,E,p,real)[0]
            rows.append(row)
        def run():
            with tempfile.TemporaryDirectory() as tmp:
                out=Path(tmp)
                result=jets.integrate(data,rows,dict(G=None,A=None),16,91,out,mock)
                with (out/'integrand.csv').open() as f:
                    self.assertEqual(len(list(csv.DictReader(f))),len(rows))
                return result
        self.assertTrue(all(map(math.isfinite,run())))
        rows[0]['qcd_single']+=.01
        with self.assertRaises(ValueError):
            run()

    def test_beam_flux(self):
        for legs in TASKS[24]:
            data=inputs(legs)
            E,p=real.born(data,.4)
            actual=jets.initial(data,.4,p,None,unit)
            Q,m=data['energy_GeV'],data['masses'][1]
            k=data['tag_pt_GeV']/math.sqrt(1-.4**2)
            # Use log z near z=0 and log(1-z) at the other endpoint.
            low=data['soft_slicing']/(1-(m/Q)**2)
            high=1-((k+math.hypot(k,m))**2-m*m)/(Q*Q-m*m)
            nodes,weights=np.polynomial.legendre.leggauss(32)
            val=0.
            for lo,left in ((1-high,True),(low,False)):
                t=math.log(.5/lo)
                a=lo*np.exp(.5*t*(nodes+1))
                z,u=(a,1-a) if left else (1-a,a)
                f=(z/u+u/z+u*z)*a/(z+u*(m/Q)**2)
                f*=np.log(data['collinear_slicing']*u*(Q/data['model']['scale'])**2)
                val+=.5*t*(weights@f)
            expected=3*data['model']['alpha_s']/math.pi*val
            self.assertLess(abs(actual/expected-1),1.e-10)


if __name__=='__main__':
    unittest.main()
