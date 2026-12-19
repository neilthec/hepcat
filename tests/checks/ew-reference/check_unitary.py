#!/usr/bin/env python3
"""Check the off-shell tensor reference and its on-shell relation to Denner."""

import csv
from pathlib import Path

from check import compare
from unitary import Bosons, Unitary, fields, mp, numerator_for, sp


def check_tensor():
    """Check projected polynomials against unreduced index sums exactly."""
    for d in (3,4,5,6):
        eye = sp.eye(d)
        p = eye[:,0]*3
        k = sp.Matrix(range(1,d+1))
        ell = p+k
        a,b = sp.Integer(11),sp.Integer(13)
        P = eye-k*k.T/a
        Q = eye-ell*ell.T/b
        expected = {'VV':0,'VA':0,'VH':0,'HVV':0}
        for i in range(1,d):
            e = eye[:,i]
            V = e*(p-k).T + 2*k.dot(e)*eye - (k+2*p)*e.T
            expected['VV'] += (V.T*P*V*Q).trace()
            expected['VA'] += (V.T*P*V).trace()
            expected['VH'] += e.dot(P*e)
            expected['HVV'] += (P*(eye-ell*ell.T/a)).trace()
        for kind, value in expected.items():
            projected = numerator_for(kind,k.dot(k),ell.dot(ell),p.dot(p),a,b,d)
            if projected*(d-1)!=value:
                raise ArithmeticError(f'Incorrect {kind} angular average in d={d}')


def check_table(model,filename,energy):
    with Path(__file__).with_name(filename).open() as f:
        table = list(csv.reader(f))
    expected = [['channel','s','uv','ir','finite','imag','duv','dir','dfinite','dimag']]
    for key,s,v,der in model.samples(energy):
        expected.append([key,mp.nstr(s,25),*fields(v),*fields(der)])
    if expected!=table:
        raise RuntimeError(f'Regenerated fixture differs from {filename}')


def check_schemes(*args):
    unit,denner = Unitary(*args),Bosons(*args)
    u,f = unit.counterterms(),denner.counterterms()
    def zero(x):
        for part in (x.uv,x.ir,x.finite):
            compare(part,0)

    # The difference of canceled Goldstone tadpoles, normalized to give
    # the fractional W and Z mass shifts in this prescription.
    w,z,h = unit.w,unit.z,unit.h
    delta = unit.prefactor*(2*unit.A(w)+unit.A(z))/(4*(1-w/z)*w)
    for field,fac in [('W',w),('Z',z),('H',3*h/2)]:
        name = 'dM2_'+field
        zero(u[name]-f[name]+fac*delta)
    for name in ('de_over_e','ds_over_s','dc_over_c','dg_over_g','dgprime_over_gprime'):
        zero(u[name]-f[name])
    zero(u['dv_over_v']-f['dv_over_v']+delta/2)
    zero(unit.sigma('AA',0))
    zero(unit.sigma('AZ',0))
    compare(u['dZ_WW'].ir/unit.prefactor,-2)
    # Check every slope including above all the two-particle cuts.
    for key,s,_,slope in (*unit.samples(),*unit.samples(400)):
        if key=='WW' and s==w:
            continue  # W-photon threshold has a dimensional IR pole.
        ds = w*mp.mpf('1e-8')
        m2,m1,p1,p2 = [unit.sigma(key,s+j*ds) for j in (-2,-1,1,2)]
        numeric = (m2-8*m1+8*p1-p2)/(12*ds)
        zero(slope-numeric)


if __name__=='__main__':
    mp.mp.dps=55
    check_tensor()
    default = Unitary()
    check_table(default,'unitary.csv',None)
    check_table(default,'unitary-timelike.csv',400)
    check_schemes()
    check_schemes('92.5','78.5','134','128','143')
    check_schemes('90','80','195','129','93')  # Open WW and ZZ at the Higgs pole.
    print('Passed 19 unitary-gauge fixtures, explicit tensor contractions in '
          'd = 3, 4, 5, 6 and three sets of pole and slope checks.')
