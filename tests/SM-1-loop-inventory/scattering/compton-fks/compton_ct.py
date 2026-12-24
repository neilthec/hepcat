"""Independent native on-shell local variation for neutral Compton transfer."""
from pathlib import Path
import sys

from compton_channels import channels

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'native-neutral'))
import massive as fks
import quark_r2
import report

CASES = tuple(channels())
TASKS = [(legs,order) for legs in CASES for order in
         (('QCD','QED') if legs[1].lower() in fks.QUARKS else ('QED',))]


def source(legs):
    a,x,b,_ = legs
    return a,b,x.lower(),x.upper()


def variation(legs,order,first=3):
    if (tuple(legs),order) not in TASKS or first not in (3,4):
        raise ValueError('Expected a neutral boson and a massive charged fermion')
    a,x,b,y = legs
    base = fks.ew.routine(x.lower(),a+b,order)
    return assemble(base,legs,first)


def assemble(base,legs,first):
    x = legs[1]
    start = base.index('      logical flip')+len('      logical flip\n')
    end = base.index('      pa=real(p(:,1)',start)
    decl = base[start:end]+f'      integer, parameter :: first={first}\n'
    decl += '      logical, parameter :: particle='+('.true.' if x.islower() else '.false.')
    start = base.index('      do ch=0,1')
    end = base.index('      subroutine endpoint',start)
    pol = base[start:end].rstrip()
    rest = base[end:]
    start = rest.index('        q0=')
    end = rest.index('        den=',start)
    rest = rest[:start]+"""        q0=rowp(0)-kin(0,a)
        q1=rowp(1)-kin(1,a)
        q3=rowp(3)-kin(3,a)
"""+rest[end:]
    if rest.count('ecm*pol(0,0)')!=1:
        raise ValueError('Missing longitudinal variation')
    rest = rest.replace('ecm*pol(0,0)','epsdot')
    return (HERE/'compton.f').read_text().replace('@INPUTS@',decl).replace(
        '@POLARIZATION@',pol).replace('@ENDPOINTS@',rest.rstrip())
