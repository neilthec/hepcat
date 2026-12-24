#!/usr/bin/env python3
"""Compare the compiled native counterterms against direct spin projections."""
from pathlib import Path
import math
import subprocess
import sys
import tempfile

from order import spins
from terms import variations,weak
from native_rate import TASKS,variation,HERE
sys.path.insert(0,str(HERE.parent/'compton-fks'))
from check_vectors import MAIN


def check(root,legs,order,first):
    source,binary = root/'probe.f',root/'probe'
    source.write_text(MAIN+variation(legs,order,first))
    subprocess.run(['gfortran','-O0',source,'-o',binary],check=True)
    q,_,f,_ = legs
    mi = float(weak.fermions[q][0])
    mf = 0. if f.startswith('n') else float(weak.fermions[f][0])
    rows,inputs = [],[]
    for energy,z,scale in [(500,.21,1.),(800,-.65,2.),(400,.45,.5)]:
        k,r = (math.sqrt((energy/2)**2-m*m) for m in (mi,mf))
        x = r*math.sqrt(1-z*z)
        p = [[energy/2,0,0,k],[energy/2,0,0,-k],
             [energy/2,x,0,r*z],[energy/2,-x,0,-r*z]]
        if first==4:
            p[2],p[3] = p[3],p[2]
        inputs.append(' '.join(map(str,[(float(weak.mz)*scale)**2,*[a for v in p for a in v]])))
        row = [0.,0.,0.]
        for h in spins(legs):
            tree,shifts,_ = variations(legs,energy,z,h,scale)
            pole,finite = shifts[int(order=='QCD')]
            row[0] += tree/4
            row[1] += finite.real/4
            row[2] += pole/4
        rows.append(row)
    reply = subprocess.check_output([binary],text=True,input='\n'.join(inputs)+'\n').splitlines()
    if len(reply)!=len(rows):
        raise ValueError('Missing native insertion')
    for line,row in zip(reply,rows):
        values = list(map(float,line.split()))
        if len(values)!=3 or not all(map(math.isfinite,values+row)) or row[0]<=0:
            raise ValueError('Invalid variation')
        error = max(abs(a-b) for a,b in zip(values,row))/row[0]
        if error>1e-11:
            raise ValueError((legs,order,first,values,row,error))
        yield error


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        errors = [eps for i,(legs,order) in enumerate(TASKS)
                  for eps in check(Path(work),legs,order,3+(i%2))]
        if len(errors)!=216:
            raise ValueError('Incomplete quark-lepton grid')
        print(len(errors),'compiled insertions, maximum residual / Born',max(errors))
