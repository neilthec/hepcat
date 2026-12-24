#!/usr/bin/env python3
"""Validate all compiled W G counterterms against the independent spin records."""
from math import fsum, isfinite, log
from pathlib import Path
import csv
import subprocess
import tempfile

from gluon_weak import channels, op, routine

DRIVER = """      program check
      implicit none
      double precision p(0:3,4),mu2,b,v(2)
      integer ierr
      do
        read(*,*,iostat=ierr) mu2,p
        if(ierr.lt.0)exit
        if(ierr.ne.0)error stop 'Invalid point'
        call os_ew_shift(p,mu2,b,v)
        write(*,*) b,v
      enddo
      end
"""


def records(name):
    with (op.HERE/(name+'.csv')).open() as f:
        for row in csv.DictReader(f):
            beam,q = row['process'],row['field']
            if (beam,q) in channels():
                yield (beam,q,float(row['energy']),float(row['cosine']),float(row['mu'])),row


def test(folder, order, beam, q):
    source = folder/'test.f'
    source.write_text(DRIVER+routine(q,beam,order))
    program = folder/'check'
    subprocess.run(['gfortran','-O2','-o',program,source],check=True)
    sect = 'ew' if order=='QED' else 'qcd'
    averages = dict(records(sect+'-averaged'))
    local = list(records(sect+'-subtractions'))
    expected,inputs=[],[]
    for key,row in averages.items():
        if key[:2]!=(beam,q):
            continue
        _,_,energy,cosine,scale=key
        _,_,_,sign,points,*_=op.kinematics_g(beam,q,energy,cosine)
        momenta=(*points[:2],*(points[2:] if sign>0 else points[2:][::-1]))
        ps=[float(v) for p in momenta for v in p]
        shifts=[r for k,r in local if k==key]
        if len(shifts)!=24 or len({tuple(r['h'+str(i)] for i in range(1,5)) for r in shifts})!=24:
            raise ValueError('Incomplete or duplicated helicities')
        born=float(row['born'])
        finite,pole=(fsum(float(r[name]) for r in shifts)/48 for name in ('ct_re','ct_pole'))
        for mu in (scale,2*scale):
            # The six-flavor MS coupling shift is a pole only.
            slope=pole+(7*float(op.A)*born if sect=='qcd' else 0)
            inputs.append(' '.join(map(str,[mu**2,*ps])))
            expected.append([born,finite+slope*log((mu/scale)**2),pole])
    if len(expected)!=6:
        raise ValueError('Incomplete fixed-point benchmark')
    results=subprocess.check_output([program],input='\n'.join(inputs)+'\n',text=True).splitlines()
    if len(results)!=len(expected):
        raise ValueError('Missing checks')
    worst=0
    for line,ref in zip(results,expected):
        actual=list(map(float,line.split()))
        errors=[abs(a-r)/ref[0] for a,r in zip(actual,ref)]
        if len(actual)!=3 or not all(isfinite(x) and x<1e-10 for x in errors):
            raise ValueError((order,beam,q,actual,ref,errors))
        worst=max(worst,*errors)
    return worst


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        for order in ('QED','QCD'):
            errors=[test(Path(tmp),order,beam,q) for beam,q in channels()]
            print(order,len(errors)*6,'cases. Maximum error in Born units',max(errors))
