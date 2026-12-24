"""Compare all 27 compiled four-quark insertions against the independent spin sum."""
from itertools import product
import math
from pathlib import Path
import subprocess
import tempfile

from four_quarks import channels, routine, terms


def check(root, group, a, b):
    path = root/'verify.f'
    path.write_text("""      program check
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
""" + routine(group,a,b))
    binary = root/'verify'
    subprocess.run(['gfortran','-O0',path,'-o',binary],check=True)
    m = [float(terms.external(q)[0]) for q in terms.state(a,b,group)]
    missing = sum(terms.external(q)[0]**2 for q in 'udcs')
    lines, targets = [], []
    for energy,z,scale,ratio in [(500,.4,1.,1.),(800,-.27,2.,1.15),
                              (500,.8,.5,.98)]:
        mu = scale*float(terms.weak.mz)
        ei,ef = [(energy**2+m[i]**2-m[i+1]**2)/(2*energy) for i in (0,2)]
        ki,kf = math.sqrt(ei**2-m[0]**2), math.sqrt(ef**2-m[2]**2)
        x = kf*math.sqrt(1-z*z)
        lines.append(' '.join(map(str,[mu**2,ratio*float(terms.GS),ei,0,0,ki,energy-ei,0,0,-ki,
                                       ef,x,0,kf*z,energy-ef,-x,0,-kf*z])))
        row = [0.]*9
        for spin in product((-1,1),repeat=4):
            born, shifts = terms.shifts_for(group,a,b,energy,z,spin,scale,missing)
            row[0] += sum(x*ratio**(2*i) for i,x in enumerate(born))/36
            for i,(pole,finite,_,rational) in enumerate(shifts):
                row[1+2*i] += (finite+rational)*ratio**(2*i)/36
                row[2+2*i] += pole*ratio**(2*i)/36
        targets.append(row)
    rows = subprocess.check_output([binary],text=True,input='\n'.join(lines)+'\n').splitlines()
    if len(rows) != len(lines):
        raise ValueError('Incomplete compiled check')
    worst = 0
    for line,target in zip(rows,targets):
        values = list(map(float,line.split()))
        if len(values)!=9 or not all(map(math.isfinite,values)):
            raise ValueError('Malformed weight')
        error = max(abs(x-y) for x,y in zip(values,target))/abs(target[0])
        if error > 1.e-11:
            raise ValueError((group,a,b,values,target))
        worst = max(worst,error)
    return worst


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        results = [check(Path(work),*case) for case in channels()]
        if len(results)!=27:
            raise ValueError('Incomplete four-quark inventory')
        print(3*len(results),'four-quark insertions, maximum residual / Born',max(results))
