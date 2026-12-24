"""Native W transfer, differentiated in the physical mass prescription."""
from pathlib import Path
import sys

from weak_channels import channels

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from current_ct import line,terms,semileptonic

CASES = tuple(channels())
QUARKS = set('udcstb')
TASKS = [(legs,order) for legs in CASES for order in
         (('QCD','QED') if legs[1].lower() in QUARKS else ('QED',))]


def variation(legs,order,first=3):
    if (tuple(legs),order) not in TASKS or first not in (3,4):
        raise ValueError('Expected a charge-changing weak transfer')
    qcd = order=='QCD'
    fields = [f.lower() for f in legs]
    weak = terms.weak
    dg,dw = semileptonic.charged_parameters()
    dt = terms.constants()[4]
    if qcd:
        dg = dw = dt = terms.ZERO
    vector = 2*dg
    masses,delta = [],[]
    for field in fields:
        m,_,_,(left,right),dm,_ = terms.external_data(field,'qcd' if qcd else 'ew','physical')
        if qcd and field not in QUARKS:
            dm = left = right = terms.ZERO
        vector += left/2
        delta.append(dm+(right-left)/2)
        masses.append(m)
    signs = ','.join('1' if f.islower() else '-1' for f in legs)
    u,x = (3,1) if legs[0].islower() else (1,3)
    y,l = (4,2) if legs[1].islower() else (2,4)
    decl = [f'      integer, parameter :: first={first},sg(4)=(/{signs}/)',
            f'      integer, parameter :: u={u},x={x},y={y},l={l}',
            '      integer, parameter :: jl(2)=(/x,u/),kr(2)=(/y,l/)']
    for key,value in dict(mw2=weak.w,mz2=terms.Z,gw2=(weak.e/weak.sw)**2/2).items():
        decl.append(line(key,value))
    for i,mass in enumerate(masses,1):
        decl.append(line('m'+str(i),mass))
    decl.append('      real*16, parameter :: m(4)=(/m1,m2,m3,m4/)')
    for name,value in dict(wvec=vector,dw=dw,dt=dt,d1=delta[0],d2=delta[1],
                           d3=delta[2],d4=delta[3]).items():
        decl.append(line(name+'(2)',(value.finite,value.uv+value.ir)))
    return (HERE/'weak_ct.f').read_text().replace('@INPUTS@','\n'.join(decl))
