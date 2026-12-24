"""Compare compiled neutral gluon-beam counterterms to independent spin variations."""
from itertools import product
from math import isfinite
from pathlib import Path
import subprocess
import tempfile

from gluon_ct import routine, op, ew


def check(directory,beam,q,order):
    src,exe = directory/'check.f', directory/'check'
    src.write_text("""      program check
      implicit none
      integer ierr
      real*8 m,p(0:3,4),b,v(2)
      do
        read(*,*,iostat=ierr)m,p
        if(ierr.lt.0)exit
        if(ierr.ne.0)error stop
        call os_ew_shift(p,m,b,v)
        write(*,*)b,v
      enddo
      end
""" + routine(q,beam,order))
    subprocess.run(['gfortran','-O0',src,'-o',exe],check=True)
    refs, lines = [], []
    for energy,z in [(500,-.4),(800,.27),(500,.79)]:
        kin = op.kinematics_g(beam,q,energy,z)
        lines.append(' '.join([str(float(op.MU**2)),*(str(float(y)) for p in kin[4] for y in p)]))
        rates = [0.,0.,0.]
        spins = [op.ONE[x] for x in beam]+[(-1,1),(-1,1)]
        for spin in product(*spins):
            _,b,delta,r,_ = op.interference(beam,q,energy,z,spin,
                'qcd' if order=='QCD' else 'ew','physical',sum(op.weak.fermions[f][0]**2 for f in 'udcs'))
            rates[0] += b
            rates[1] += float(op.mp.re(delta.finite))+r
            rates[2] += float(delta.uv+delta.ir)
        refs.append([x/(8**beam.count('G')*len(spins[0])*len(spins[1])) for x in rates])
    out = subprocess.check_output([exe],text=True,input='\n'.join(lines)+'\n').splitlines()
    if len(out)!=len(refs):
        raise ValueError('Incomplete check')
    worst = 0
    for ref,row in zip(refs,out):
        v = list(map(float,row.split()))
        if len(v)!=3 or not all(map(isfinite,v)):
            raise ValueError(row)
        err = max(abs(x-y) for x,y in zip(v,ref))/ref[0]
        if err>1.e-10:
            raise ValueError((beam,q,order,ref,v,err))
        worst = max(worst,err)
    return worst


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        results = [check(Path(tmp),beam,q,order)
                   for beam,q,order in product(('GA','GZ','Gh','GG'),ew.QUARKS,('QED','QCD'))]
    print(len(results)*3,'gluon-beam checks. Maximum error in Born units',max(results))
