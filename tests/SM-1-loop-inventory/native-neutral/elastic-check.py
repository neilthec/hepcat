#!/usr/bin/env python3
"""Compare the local four-gluon terms with independent spin and color contractions."""
from itertools import product
from math import fsum, isfinite, log, sqrt
from pathlib import Path
import subprocess
import sys
import tempfile

from elastic_ct import HERE, op, routine

sys.path.insert(0,str(HERE.parents[1]/'checks/gluon-elastic-madloop'))
from four_gluons import controls, SPINS


def check(work):
    (work/'check.f').write_text("""      program test
      implicit none
      double precision p(0:3,4),mu2,b,v(2)
      integer ios
      do
        read(*,*,iostat=ios) mu2,p
        if(ios.lt.0)exit
        if(ios.ne.0)error stop 'Invalid point'
        call os_ew_shift(p,mu2,b,v)
        write(*,*) b,v
      enddo
      end
"""+routine())
    subprocess.run(['gfortran','-O2','-o','check','check.f'],cwd=work,check=True)
    expected,inputs=[],[]
    missing=sum(op.weak.fermions[q][0]**2 for q in 'udcs')
    for energy,c in product((300.,500.,800.),(-.93,-.4,0.,.27,.975)):
        e=energy/2
        p=e*sqrt(1-c*c)
        ps=(e,0,0,e,e,0,0,-e,e,p,0,e*c,e,-p,0,-e*c)
        spin=[controls(energy,c,h,missing) for h in SPINS]
        born=fsum(r[0] for r in spin)/256
        rat=fsum(r[3] for r in spin)/256
        for fraction in (1.,.5,2.):
            mu=float(op.MU)*fraction
            logsum=fsum(log((mu/float(op.weak.fermions[q][0]))**2) for q in 'udcsbt')
            expected.append([born,rat-8*float(op.A)*logsum*born/3,-30*float(op.A)*born])
            inputs.append(' '.join(map(str,[mu*mu,*ps])))
    lines=subprocess.check_output(['./check'],cwd=work,text=True,input='\n'.join(inputs)+'\n').splitlines()
    if len(lines)!=len(expected):
        raise ValueError('Missing local checks')
    worst=0
    for line,ref in zip(lines,expected):
        actual=list(map(float,line.split()))
        errors=[abs(a-b)/ref[0] for a,b in zip(actual,ref)]
        if len(actual)!=3 or not all(isfinite(v) and v<1e-11 for v in errors):
            raise ValueError((actual,ref,errors))
        worst=max(worst,*errors)
    print(len(lines),'local checks. Maximum error in Born units',worst)


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
