#!/usr/bin/env python3
"""Check native local variations against the separately oriented helicity sum."""
from itertools import product
import math
from pathlib import Path
import runpy
import subprocess
import tempfile

from quark_channels import channels
from paired_channels import channels as paired
from spacelike import HERE, routine, terms

transfer = runpy.run_path(str(HERE.parent/'quark-transfer/terms.py'))
projected = transfer['projected']
PROGRAM = """      program check
      implicit none
      real*8 p(0:3,4),mu2,g,bt,ct(2,0:3)
      integer status
      do
        read(*,*,iostat=status) mu2,g,p
        if(status.lt.0)exit
        if(status.ne.0)error stop
        call four_shift(p,mu2,g,bt,ct)
        write(*,*)bt,ct
      enddo
      end
"""


def check(root,legs):
    a,b = legs[:2]
    ma,mb = [float(terms.external(x.lower())[0]) for x in (a,b)]
    missing = sum(terms.external(x)[0]**2 for x in 'udcs')
    path,binary = root/'shift.f',root/'shift'
    path.write_text(PROGRAM+routine(legs))
    subprocess.run(['gfortran','-O0',path,'-o',binary],check=True)
    inputs,targets = [],[]
    for e,z,scale,ratio in [(500,.4,1.,1.),(800,-.27,2.,1.15),(500,.79,.5,.98)]:
        mu = scale*float(terms.weak.mz)
        en = (e**2+ma**2-mb**2)/(2*e)
        q = math.sqrt(en**2-ma**2)
        x = q*math.sqrt(1-z*z)
        p = [en,0,0,q,e-en,0,0,-q,en,x,0,q*z,e-en,-x,0,-q*z]
        inputs.append(' '.join(map(str,[mu**2,ratio*float(terms.GS),*p])))
        row = [0.]*9
        divisor = 72 if a==b else 36
        for spin in product((-1,1),repeat=4):
            trees = projected(a,b,e,z,spin)
            born,ct = terms.shift_terms(terms.interference_terms(trees),scale,missing)
            row[0] += sum(x*ratio**(2*i) for i,x in enumerate(born))/divisor
            for i,(pole,finite,_,rational) in enumerate(ct):
                row[1+2*i] += (finite+rational)*ratio**(2*i)/divisor
                row[2+2*i] += pole*ratio**(2*i)/divisor
        targets.append(row)
    rows = subprocess.check_output([binary],text=True,input='\n'.join(inputs)+'\n').splitlines()
    if len(rows)!=len(targets):
        raise ValueError('Truncated local cross-check')
    for line,target in zip(rows,targets):
        values = list(map(float,line.split()))
        if len(values)!=9 or not all(map(math.isfinite,values+target)) or target[0]<=0:
            raise ValueError('Malformed native shift')
        error = max(abs(x-y) for x,y in zip(values,target))/target[0]
        if error>1e-11:
            raise ValueError((legs,error,values,target))
        yield error
    projected.cache_clear()


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        errors = [r for legs in (*channels(),*paired()) for r in check(Path(work),legs)]
        if len(errors)!=216:
            raise ValueError('Incomplete transfer grid')
        print(len(errors),'compiled insertions, maximum residual / Born',max(errors))
