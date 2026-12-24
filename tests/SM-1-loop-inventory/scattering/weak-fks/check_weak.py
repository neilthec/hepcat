#!/usr/bin/env python3
"""Compare the compiled weak-transfer shifts with the fixed-spin projections."""
from itertools import product
import math
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

from weak_ct import HERE, TASKS, variation

sys.path.insert(0,str(HERE.parent/'weak-transfer'))
ref = runpy.run_path(str(HERE.parent/'weak-transfer/terms.py'))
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
    denom = 4*3**ref['group'](legs)
    for e,z,s in [(500,.4,1.),(800,-.27,2.),(500,.79,.5)]:
        _,p,_ = ref['kinematics'](legs,e,z)
        p = list(p)
        if first==4:
            p[2],p[3] = p[3],p[2]
        mu2 = float(ref['weak'].mz*s)**2
        inputs.append(' '.join(map(str,[mu2,*[float(x) for en,px,pz in p for x in (en,px,0,pz)]])))
        row = [0.,0.,0.]
        for h in product((-1,1),repeat=4):
            born,shifts,_ = ref['variations'](legs,e,z,h,s)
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
    ref['tree'].cache_clear()


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        errors = [eps for i,(legs,order) in enumerate(TASKS)
                  for eps in check(Path(work),legs,order,3+(i%2))]
        if len(errors)!=648:
            raise ValueError('Incomplete weak transfer grid')
        print(len(errors),'compiled insertions, maximum residual / Born',max(errors))
