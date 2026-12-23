#!/usr/bin/env python3
"""Check the actual emitted Fortran pole against a 70-digit invariant."""
from decimal import Decimal as D, localcontext
from itertools import product
from pathlib import Path
import subprocess
import tempfile

from native import external_pole, mg


def points():
    with localcontext() as ctx:
        ctx.prec = 70
        # Generate the spatial components on shell in high precision.
        # The reference uses the expanded Lorentz square directly.
        for mass, energy, gap in product(mg.MASS.values(), ('.00025', '.3', '20', '90'),
                                         ('1e-13','5e-13','1e-10','1e-6','.1','1','1.99')):
            m, e, r, c = D(str(mass)), D('249.99'), D(energy), 1-D(gap)
            p = (e*e-m*m).sqrt()
            transverse = r*(1-c*c).sqrt()
            q = (e,D(0),D(0),p)
            k = (r,transverse,D(0),r*c)
            ref = (e+r)**2-(p+r*c)**2-transverse**2-m*m
            yield ' '.join(map(str,(m,*q,*k))), float(ref)


def main():
    inputs,refs = zip(*points())
    with tempfile.TemporaryDirectory() as root:
        src = Path(root)/'check.f'
        binary = Path(root)/'check'
        src.write_text("""      program pole
      implicit none
      real*8 pq(0:3),pk(0:3),m1,ratio,ds,old
      integer ierr
      do
      read(*,*,iostat=ierr) m1,pq,pk
      if(ierr.lt.0)exit
      if(ierr.gt.0)error stop
      old=(pq(0)+pk(0))**2-sum((pq(1:3)+pk(1:3))**2)-m1**2
""" + external_pole(1) + """      write(*,*) old,ds
      enddo
      end
""")
        subprocess.run(['gfortran','-O2',src,'-o',binary],check=True)
        rows = subprocess.check_output([binary],text=True,input='\n'.join(inputs)+'\n').splitlines()
    mg.check(len(rows)==len(refs),'Incomplete pole test')
    raw,stable = [],[]
    for line,ref in zip(rows,refs):
        d,s = map(float,line.split())
        raw.append(abs(d/ref-1))
        stable.append(abs(s/ref-1))
        mg.check(s>0 and stable[-1]<1e-11,'External invariant mismatch')
    print(len(rows),'invariants. Maximum relative error, raw and stable:',max(raw),max(stable))


if __name__=='__main__':
    main()
