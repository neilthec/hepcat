"""Cross the two-body local on-shell variations into partonic jet coefficients."""
from pathlib import Path

from jet_channels import ORDER, channels
import compton_ct
import g_ct
import w_ct
import gluon_ct

HERE = Path(__file__).resolve().parent
CASES = tuple(channels())
TASKS = [(legs,order) for legs in CASES for order in ('QCD','QED')]


def source(legs):
    a,x,b,y = legs
    if ORDER['annihilation'](legs):
        return b,y,a,x
    if a.startswith('W'):
        w,_,q,f = w_ct.source((a,x,'A',y))
        return w,'G',q,f
    return 'G',a,x.lower(),x.upper()


def divisor(legs):
    return ORDER['colors'](legs)*ORDER['initial'](legs)*(2 if legs[2]==legs[3] else 1)


def pair(base,legs,first):
    # Time reverse the independent spin/color summed local term, using
    # the MadFKS initial average and a single identical-particle factor.
    a,b,q,f = source(legs)
    average = 8**legs.count('G')*ORDER['initial']((a,b,q,f))
    if base.count('os_ew_shift')!=2:
        raise ValueError('Unexpected pair routine')
    return base.replace('os_ew_shift','os_ew_pair')+f"""
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*8, parameter :: fac={average}d0/{divisor(legs)}d0
      call os_ew_pair(p(:,(/{first},{7-first},1,2/)),mu2,bt,ct)
      bt=fac*bt
      ct=fac*ct
      end subroutine os_ew_shift
"""


def variation(legs,order,first=3):
    if (tuple(legs),order) not in TASKS or first not in (3,4):
        raise ValueError('Expected two massive quarks and a final gluon')
    a,b,q,_ = source(legs)
    base = gluon_ct.routine(q,a+b,order)
    if ORDER['annihilation'](legs):
        return pair(base,legs,first)
    if a.startswith('W'):
        src = w_ct.assemble(base,legs,first,a)
        average = 'factor=1._16/(2*merge(3,nb,lead.eq.1))'
        begin = src.index('              if(lo.eq.hi)then')
    else:
        src = compton_ct.assemble(base,legs,first)
        if b!='G':
            src = src.replace('integer, parameter :: lead=1','integer, parameter :: lead=2')
        src = src[:src.index('      subroutine scalar_exchange')]
        src += '      end subroutine os_ew_shift'
        average = 'factor=1._16/(2*merge(na,nb,lead.eq.1))'
        begin = src.index('              if(na.eq.1.or.nb.eq.3)')
    # Only GG requires the extra ordered-color commutator. One gluon
    # gives a single color norm Tr(T^a T^a)=4.
    if a+b=='GG':
        begin = src.index('              call open_line')
        end = src.index('            enddo',src.index('              total=total+2*a0*a1'))
        src = src[:begin]+(HERE/'color.f').read_text()+src[end:]
        src = src.replace('      logical flip','      real*16 current(0:3)\n      logical flip')
        norm = 1
    else:
        src = src[:begin]+src[src.index('              tree=tree+a0*a0',begin):]
        norm = 4
    if src.count(average)!=1:
        raise ValueError('Missing crossing average')
    src = src.replace(average,f'factor={norm}._16/{divisor(legs)}')
    start = src.index('      total(1)=total(1)+')
    end = src.index('      ct=real(',start)
    scale = base[base.index('      total(1)=total(1)+'):base.index('      ct=real(')]
    return src[:start]+scale+src[end:]
