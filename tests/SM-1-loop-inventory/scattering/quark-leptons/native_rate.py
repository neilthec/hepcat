#!/usr/bin/env python3
"""Independent native annihilation of a fixed quark pair to leptons."""
from pathlib import Path
import sys

from order import channels

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'weak-fks'))
import weak_rate
from inclusive_ct import line,terms

CASES = tuple(channels())
TASKS = [(legs,order) for legs in CASES for order in ('QCD','QED')]


def variation(legs,order,first=3):
    """Direct neutral exchange with the massive quark on the incoming line."""
    if (tuple(legs),order) not in TASKS or first not in (3,4):
        raise ValueError('Expected a quark pair producing a lepton pair')
    qcd = order=='QCD'
    mi,qi,ai,(li,ri),di,_ = terms.external_data(legs[0],'qcd' if qcd else 'ew','physical')
    mf,qf,af,(lf,rf),df,_ = terms.external_data(legs[2],'ew','physical')
    de,ds2,dz,dh,dt,dv,pref = terms.constants()
    if qcd:
        lf=rf=df=de=ds2=dz=dh=dt=dv=pref=terms.ZERO
    decl = ['      integer, parameter :: colors=3,divisor=36']
    for name,x in dict(mi=mi,mf=mf,qi=qi,qf=qf,mz2=terms.Z,mh2=terms.H,
                       vev=terms.V,g2=terms.g**2,e2=terms.weak.e**2).items():
        decl.append(line(name,x))
    decl.append(line('ai(2)',tuple(ai)))
    decl.append(line('af(2)',tuple(af)))
    for name,x in dict(li=li,ri=ri,lf=lf,rf=rf,common=di+df-2*dv+(li+ri+lf+rf)/2,
                       de=de,ds2=ds2,dz=dz,dh=dh,dt=dt,pref=pref).items():
        decl.append(line(name+'(2)',(x.finite,x.uv+x.ir)))
    src = (HERE.parent/'inclusive_ct.f').read_text().replace('@INPUTS@','\n'.join(decl))
    if first==4:
        src = src.replace('p(0,3)','p(0,4)').replace('p(1:3,3)','p(1:3,4)')
    return src


def request(i):
    return weak_rate.Request(i,TASKS,variation)


if __name__=='__main__':
    weak_rate.main(CASES,TASKS,request,981127,__doc__)
