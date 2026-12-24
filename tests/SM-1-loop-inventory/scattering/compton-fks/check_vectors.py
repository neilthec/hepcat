#!/usr/bin/env python3
"""Check the compiled W and gluon crossings against the independent fixed-spin MadLoop grid."""
import argparse
import math
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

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


def check(root,legs,order,first,ct,ref,order_api,gluon):
    dest,binary = root/'test.f',root/'test'
    dest.write_text(MAIN+ct.variation(legs,order,first))
    subprocess.run(['gfortran','-O0',dest,'-o',binary],check=True)
    rows,inputs = [],[]
    # The native spin average counts a sterile neutrino polarization.
    denom = (order_api['initial'](legs,sterile=True) if not gluon
             else order_api['initial'](legs))
    spins = list(order_api['spins'](legs))
    for e,z,s in [(500,.4,1.),(800,-.27,2.),(500,.79,.5)]:
        p = list(ref['momenta'](legs,e,z) if not gluon else ref['coordinates'](legs,e,z)[1])
        if first==4:
            p[2],p[3] = p[3],p[2]
        mu2 = float(ref['weak'].mz*s)**2
        inputs.append(' '.join(map(str,[mu2,*[float(x) for q in p for x in q]])))
        row = [0.,0.,0.]
        for h in spins:
            born,shifts,*_ = ref['variations'](legs,e,z,h,s)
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gluon',action='store_true')
    args = parser.parse_args()
    if args.gluon:
        import g_ct as ct
        source = ct.HERE.parent/'compton-g'
    else:
        import w_ct as ct
        source = ct.HERE.parent/'compton-w'
    sys.path.insert(0,str(source))
    ref = runpy.run_path(str(source/'terms.py'))
    order_api = runpy.run_path(str(source/'order.py'))
    with tempfile.TemporaryDirectory() as work:
        errors = [eps for i,(legs,order) in enumerate(ct.TASKS)
                  for eps in check(Path(work),legs,order,3+(i%2),ct,ref,order_api,args.gluon)]
        if len(errors)!=(288 if args.gluon else 864):
            raise ValueError('Incomplete crossing grid')
        print(len(errors),'compiled insertions, maximum residual / Born',max(errors))


if __name__=='__main__':
    main()
