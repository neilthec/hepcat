"""Local massive counterterm for a charged W and an incident gluon.

The color-summed interference is averaged over the three W states, two
gluon helicities and eight gluon colors. Both Born and shift are emitted
at the benchmark strong coupling. The calling driver supplies any change
of this coupling, with two powers for Born and EW or four for QCD.
"""
from pathlib import Path
import sys

from ew import line

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'checks/gluon-quark-madloop'))
import operators as op
import variation as v


def channels():
    for beam in ('W+G','W-G'):
        for f in ('u','c','t'):
            yield beam, f if beam=='W+G' else f.upper()


def routine(q, beam, order):
    """Emit os_ew_shift(p,mu2,bt,ct), with the up-type daughter first."""
    if (beam,q) not in channels() or order not in ('QCD','QED'):
        raise ValueError('Expected W+G or W-G into the corresponding quark pair')
    sector = 'ew' if order=='QED' else 'qcd'
    _,f,b,sign = v.channel(beam,q)
    m,_,_,left,dm,_ = v.data(f,sector,'physical')
    n,_,_,right,dn,_ = v.data(b,sector,'physical')
    _,_,_,_,_,dg,wave,*_ = v.couplings(sector)
    if abs(float(op.GS)-1.117)>1e-14:
        raise ValueError('The native strong-coupling normalization changed')
    # Global term per incident gluon. The MSbar coupling pole has no
    # finite scale logarithm, unlike the massive external-field shifts.
    gleg = op.GLEG if order=='QCD' else v.ZERO
    coupling_pole = -op.A*op.mp.mpf('3.5') if order=='QCD' else 0
    decl = [f'      integer, parameter :: orientation={sign}',
            '      integer, parameter :: nb=2,lo=0,hi=1']
    for name, x in dict(m=m,n=n,mb2=0,mw2=v.W,mz2=v.Z,gw=v.GW,
                        coupling_pole=coupling_pole).items():
        decl.append(line(name,x))
    for name, x in dict(cx=(op.GS,op.GS),cy=(op.GS,op.GS),mi=(n,m)).items():
        decl.append(line(name+'(0:1)',x))
    for name,x in dict(dx0=v.ZERO,dx1=v.ZERO,dy0=v.ZERO,dy1=v.ZERO,
                       lx0=left[0],lx1=left[1],ry0=right[0],ry1=right[1],
                       wa=wave['W']+gleg,di0=dn,di1=dm,dg=dg).items():
        decl.append(line(name+'(2)',(x.finite,x.uv+x.ir)))
    # W and G have no common three-boson interaction. Reuse the two
    # ordered quark-line contractions and no neutral or charged exchange.
    text = (HERE/'ew-weak.f').read_text()
    start = text.index('              if(lo.eq.hi)then')
    end = text.index('              tree=tree+a0*a0',start)
    text = text[:start] + text[end:text.index('      subroutine neutral_exchange')]
    text += '      end subroutine os_ew_shift\n'
    edits = [
        ('@INPUTS@','\n'.join(decl)),
        ('factor=real(colors,16)/(3*nb)','factor=4._16/(8*3*nb)'),
        ('total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)',
         '''total(1)=total(1)+(total(2)-2*coupling_pole*tree)
     &         *log(real(mu2,16)/mz2)'''),
    ]
    for old,new in edits:
        if text.count(old)!=1:
            raise ValueError('Unexpected quark-line template at '+old)
        text=text.replace(old,new)
    return text
