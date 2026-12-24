#!/usr/bin/env python3
"""Cross-check each local scheme conversion against the per-spin variation.

Uses GNU Fortran with real*16. This tests only a translation between the
two input prescriptions of the independent MadFKS reference.
"""
import itertools
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from fks import TASKS, denominator, process, shift


def rows(legs):
    # Use the same public reference parameter setup as the native runner.
    from boson_pair import Z, correction, frame
    fields,key,slots=process(legs)
    energy,cosine=500.,.24
    momenta,states=frame(fields,energy,cosine)
    values=[]
    for spin in itertools.product(*states):
        b,d=correction(key,energy,cosine,tuple(spin[j] for j in slots),slots=slots)
        values.append((b*b,2*b*d.finite.real,2*b*(d.uv+d.ir).real))
    avg=tuple(math.fsum(x)/denominator(legs) for x in zip(*values))
    for order in ((1,2,3,4),(2,1,4,3)):
        p=[float(component)*(1 if i<=2 else -1) for i in order for component in momenta[i-1]]
        yield order,(*p,float(Z)),avg


def main():
    shift(TASKS[0],(1,2,3,4))
    driver=['      program check','      implicit none','      real*8 p(0:3,4),mu2,bt,ct(2)']
    routines=[]
    records=[]
    expect=[]
    for legs in TASKS:
        for order,data,avg in rows(legs):
            name='crossing'+str(len(records))
            driver.extend(['      read(*,*) p,mu2',f'      call {name}(p,mu2,bt,ct)',
                           '      write(*,*) bt,ct'])
            routines.append(shift(legs,order).replace('os_ew_shift',name))
            records.append(' '.join(map(str,data)))
            expect.append((legs,order,avg))
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/'audit.f'
        path.write_text('\n'.join([*driver,'      end',*routines]))
        exe=path.with_suffix('')
        subprocess.run(['gfortran','-ffixed-line-length-none','-O0','-fcheck=all',
                        path,'-o',exe],check=True)
        values=subprocess.run([exe],check=True,input='\n'.join(records)+'\n',
                              text=True,stdout=subprocess.PIPE).stdout.splitlines()
    if len(values)!=len(expect):
        raise ValueError('Incomplete counterterm test')
    maximum=0.
    for row,(legs,order,predicted) in zip(values,expect):
        actual=list(map(float,row.split()))
        if len(actual)!=3 or not all(math.isfinite(x) for x in [*predicted,*actual]):
            raise ValueError('Invalid counterterm')
        err=max(abs(a-b) for a,b in zip(predicted,actual))/predicted[0]
        if err>1.e-11:
            raise ValueError((legs,order,predicted,actual,err))
        maximum=max(err,maximum)
    print(len(values),'MadFKS local conversions, max difference in Born units',maximum)


if __name__=='__main__':
    main()
