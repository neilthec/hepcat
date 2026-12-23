#!/usr/bin/env python3
"""Check the local OS insertion independently of integration and loop export."""
from itertools import product
from math import isfinite, sqrt
from pathlib import Path
import subprocess
import tempfile

from ew import independent_inputs, routine

terms,physical=independent_inputs()


def check(folder, beam, q):
    source = folder/'check.f'
    program = folder/'check'
    source.write_text("""      program check
      implicit none
      double precision p(0:3,4),v(2),b,mu2
      integer ierr
      do
        read(*,*,iostat=ierr) mu2, p
        if (ierr.lt.0) exit
        if (ierr.ne.0) error stop 'invalid point'
        call os_ew_shift(p,mu2,b,v)
        write(*,*) b,v
      enddo
      end
""" + routine(q, beam))
    subprocess.run(['gfortran','-O1','-o',program,source],check=True)
    pars=physical.inputs()
    rows=[]
    expected=[]
    for E,c in ((500,-.4),(800,.27),(500,.79999),(400,.13)):
        m=float(terms.external_data(q,'ew','physical')[0])
        a=pars['MH']**2 if beam=='hh' else 0.
        e=(E*E+a-pars['MH']**2)/(2*E)
        k=sqrt(e*e-a)
        p=sqrt(E**2/4-m*m)
        x=p*sqrt(1-c*c)
        rows.append(' '.join(map(str,[pars['MZ']**2,e,0,0,k,E-e,0,0,-k,
                                        E/2,x,0,p*c,E/2,-x,0,-p*c])))
        pols=(-1,1) if beam=='Ah' else (0,)
        pieces=[]
        for spin in product(pols,[0],[-1,1],[-1,1]):
            v,t=terms.amplitude(beam,q,E,c,spin,'ew')
            pieces.append((v*v,2*v*t.finite,2*v*(t.uv+t.ir)))
        expected.append([float(terms.mp.re(sum(col))*3/len(pols)) for col in zip(*pieces)])
    out=subprocess.check_output([program],text=True,input='\n'.join(rows)+'\n').splitlines()
    if len(out)!=len(rows):
        raise ValueError('Incomplete OS comparison')
    largest=0.
    for r,a in zip(out,expected):
        if len(r.split())!=3 or a[0]<=0:
            raise ValueError('Missing coefficient or vanishing Born')
        errors=[abs(x-y)/a[0] for x,y in zip(map(float,r.split()),a)]
        if not all(isfinite(e) and e<1.e-10 for e in errors):
            raise ValueError(f'OS comparison failed for {beam} {q}: {r} vs {a}')
        largest=max(largest,*errors)
    return largest


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        error=max(check(Path(work),beam,q) for beam,q in product(('Ah','hh'),'udscbt'))
        print(f'48 Born and local EW comparisons. Maximum difference {error:.3g} in Born units.')
