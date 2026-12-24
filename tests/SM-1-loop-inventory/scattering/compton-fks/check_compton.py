#!/usr/bin/env python3
"""Compare the compiled Compton shifts with the fixed-spin projections."""
from itertools import product
import math
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

from compton_ct import HERE,TASKS,variation,fks

sys.path.insert(0,str(HERE.parent/'compton'))
ref = runpy.run_path(str(HERE.parent/'compton/terms.py'))
MAIN = """      program probe
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      integer status
      do
        read(*,*,iostat=status) mu2,p
        if(status.lt.0)exit
        if(status.ne.0)error stop
        call os_ew_shift(p,mu2,bt,ct)
        write(*,*)bt,ct
      enddo
      end
"""


def check(root,legs,order,first):
    dest,binary = root/'test.f',root/'test'
    dest.write_text(MAIN+variation(legs,order,first))
    subprocess.run(['gfortran','-O0',dest,'-o',binary],check=True)
    rows,inputs = [],[]
    a,x,b,_ = legs
    ps = a+b
    denom = 2*len(fks.ew.SPINS[a])
    spins = list(product(fks.ew.SPINS[a],(-1,1),fks.ew.SPINS[b],(-1,1)))
    m = ref['external_data'](x.lower(),'ew','physical')[0]
    masses = dict(A=0,Z=ref['weak'].mz,h=ref['weak'].mh)
    def momenta(boson,e,z):
        energy = (e**2+masses[boson]**2-m*m)/(2*e)
        q = ref['mp'].sqrt(energy**2-masses[boson]**2)
        px = q*math.sqrt(1-z*z)
        return [[energy,px,q*z],[e-energy,-px,-q*z]]
    for e,z,s in [(500,.4,1.),(800,-.27,2.),(500,.79,.5)]:
        p = momenta(a,e,1.)+momenta(b,e,z)
        if first==4:
            p[2],p[3] = p[3],p[2]
        mu2 = float(ref['weak'].mz*s)**2
        inputs.append(' '.join(map(str,[mu2,*[float(x) for en,px,pz in p for x in (en,px,0,pz)]])))
        row = [0.,0.,0.]
        for h in spins:
            born,shifts,_ = ref['variations'](ps,x,e,z,h,s)
            pole,finite = shifts[int(order=='QCD')]
            row[0] += born/denom
            row[1] += finite.real/denom
            row[2] += pole/denom
        rows.append(row)
    reply = subprocess.check_output([binary],text=True,input='\n'.join(inputs)+'\n').splitlines()
    if len(reply)!=len(rows):
        raise ValueError('Truncated compiled variation check')
    for line,row in zip(reply,rows):
        values = list(map(float,line.split()))
        if len(values)!=3 or not all(map(math.isfinite,values+row)) or row[0]<=0:
            raise ValueError('Invalid variation')
        error = max(abs(a-b) for a,b in zip(values,row))/row[0]
        if error>1e-11:
            raise ValueError((legs,order,first,values,row,error))
        yield error
    ref['plane'].cache_clear()
    ref['frame'].cache_clear()


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        errors = [eps for i,(legs,order) in enumerate(TASKS)
                  for eps in check(Path(work),legs,order,3+(i%2))]
        if len(errors)!=810:
            raise ValueError('Incomplete Compton grid')
        print(len(errors),'compiled insertions, maximum residual / Born',max(errors))
