#!/usr/bin/env python3
"""Check the independent Feynman-gauge fixture before using it in CTest."""

import csv
from pathlib import Path

from reference import Bosons, fields, mp


def compare(x,y,eps='1e-25'):
    if abs(x-y) > mp.mpf(eps)*max(abs(x),abs(y),mp.mpf(1)):
        raise ArithmeticError(f'{x} disagrees with {y}')


def check(model):
    # Check logarithmic scale dependence as a separate test of the poles.
    other = Bosons(mp.sqrt(model.z),mp.sqrt(model.w),mp.sqrt(model.h),
                   1/(4*mp.pi*model.prefactor),mp.sqrt(model.mu2)*2)
    ct = model.counterterms()
    c = model.w/model.z
    factor = model.prefactor
    compare(ct['de_over_e'].uv/factor, -mp.mpf(7)/2)
    compare((1-c)*ct['dg_over_g'].uv/factor, -mp.mpf(43)/12)
    compare(c*ct['dgprime_over_gprime'].uv/factor, mp.mpf(1)/12)
    compare(model.sigma('AA',0).finite,0)
    compare(model.sigma('AA',0,True).finite/factor,
            -3*mp.log(model.mu2/model.w)-mp.mpf(2)/3)
    compare(model.sigma('AZ',0).finite/factor,
            -2*model.w*mp.log(model.mu2/model.w)/mp.sqrt(c*(1-c)))
    compare(ct['dZ_WW'].ir/factor, -2)
    for name,s,f,df in (*model.samples(), *model.samples(400)):
        for result,slope in ((f,False),(df,True)):
            expected = (result.uv+result.ir)*mp.log(4)
            compare(other.sigma(name,s,slope).finite-result.finite,expected)
        # At the W mass the ordinary derivative does not exist.
        if name=='WW' and s==model.w:
            continue
        step = mp.mpf('1e-8')*model.w
        terms = [model.sigma(name,s+k*step) for k in (-2,-1,1,2)]
        numeric = (terms[0]-8*terms[1]+8*terms[2]-terms[3])/(12*step)
        compare(df.uv,numeric.uv)
        compare(df.finite,numeric.finite)
    # Verify the two-body discontinuity and the sign of the upper rim
    # by an independent logarithmic quadrature on each interval.
    s = mp.mpf(400)**2
    for a,b in [(model.w, model.w), (model.w, model.z), (model.z, model.h)]:
        def delta(x):
            return a*(1-x)+b*x-s*x*(1-x)
        roots = mp.polyroots([s,b-a-s,a])
        direct = mp.quad(lambda x:mp.log(model.mu2/abs(delta(x))), [0,*roots,1])
        b0 = model.bubble(s,a,b)
        compare(direct,mp.re(b0.value.finite))
        compare(mp.im(b0.value.finite),mp.pi*(roots[1]-roots[0]))
    # Denner Eq. (B.11) uses a photon mass lambda in place of Delta_IR.
    # Check that the two regulators agree on the photonic W residue
    # after Delta_IR -> log(lambda^2/mu^2), in the small lambda limit.
    a = model.w
    l = mp.log(model.mu2/a)
    photon = model.bubble(a,a,0)
    residue = (5*photon.value+6*a*photon.slope+mp.mpf(4)/3)*2/3
    ratio = mp.mpf('1e-12')   # lambda / MW
    cutoff = residue.finite + residue.ir*mp.log(ratio**2*a/model.mu2)
    expected = -4*mp.log(ratio)+mp.mpf(2)/3*(mp.mpf(1)/3+5*(1+l))
    compare(cutoff,expected)
    # Integrate the photon-mass-regulated derivative itself as a check
    # independent of the analytic endpoint continuation in reference.py.
    regulated = mp.quad(lambda x:x*(1-x)/(x*x+(1-x)*ratio**2),[0,ratio,1])
    compare(regulated,-1-mp.log(ratio),'1e-11')


def main():
    mp.mp.dps=55
    default = Bosons()
    with Path(__file__).with_name('oracle.csv').open() as f:
        table = list(csv.reader(f))
    expect = [['channel','s','uv','ir','finite','imag','duv','dir','dfinite','dimag']]
    for name,s,sigma,derivative in default.samples():
        expect.append([name,mp.nstr(s,25),*fields(sigma),*fields(derivative)])
    if table!=expect:
        raise RuntimeError("Regenerated fixture differs from oracle.csv")
    with Path(__file__).with_name('timelike.csv').open() as f:
        table = list(csv.reader(f))
    expect = [expect[0]]
    for name,s,sigma,derivative in default.samples(400):
        expect.append([name,mp.nstr(s,25),*fields(sigma),*fields(derivative)])
    if table!=expect:
        raise RuntimeError("Regenerated fixture differs from timelike.csv")
    check(default)
    check(Bosons('92.5','78.5','134','128','143'))
    print("Passed 19 fixture rows, two sets of scale, derivative, UV and W infrared checks.")


if __name__ == '__main__':
    main()
