"""Massive local variations for gluon and neutral boson beams in MadFKS."""
from pathlib import Path
import sys

import ew

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'checks/gluon-quark-madloop'))
import operators as op


def routine(q,beam,order):
    if beam in ('W+G','W-G'):
        import gluon_weak
        return gluon_weak.routine(q,beam,order)
    if beam not in ('GA','GZ','Gh','GG') or order not in ('QCD','QED'):
        raise ValueError('Unsupported gluon order')
    # The two neutral endpoints already have the right two-component
    # kinematics. Replace just the gluon couplings and their variations.
    src = ew.routine(q,beam.replace('G','A'),order)
    count = beam.count('G')
    strong = order=='QCD'
    def edit(old,new):
        nonlocal src
        if src.count(old)!=1:
            raise ValueError('Unexpected open-line source '+old)
        src = src.replace(old,new)
    wave = op.GLEG if strong else op.ZERO
    missing = sum(op.weak.fermions[f][0]**2 for f in 'udcs')
    constants = [
        ew.line('gs',op.GS), ew.line('gl(2)',(wave.finite,wave.uv+wave.ir)),
        ew.line('ggmass',-2*op.A*missing if strong else 0),
        ew.line('beta',7*op.A*count if strong else 0),
    ]
    edit('      logical flip','''      logical flip
      real*16 by(0:1),dy(2,0:1),comm,cc(2),norm
'''+ '\n'.join(constants))
    edit('        if(n.eq.2)then\n          coupling=eq',
         '        if(leg.lt.'+str(count)+''')then
          coupling=gs
          dc=gs*gl
        else if(n.eq.2)then
          coupling=eq''')
    edit('              if(na.eq.1.or.nb.eq.3)call scalar_exchange','')
    edit('              if(na.ne.1.and.nb.eq.1)call vector_exchange','')
    edit('      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)',
         '      total(1)=total(1)+(total(2)+tree*beta)*log(real(mu2,16)/mz2)')
    if count==1:
        edit('      factor=real(colors,16)/(na*nb)','      factor=4._16/(8*na*nb)')
        return src
    edit('      factor=real(colors,16)/(na*nb)','      factor=1._16/(64*na*nb)')
    edit('              call open_line','''              by=0
              dy=0
              call open_line''')
    edit('            a0=a0+b\n            a1=a1+b*((res(:,i)+res(:,j))/2',
         '''            by(a)=by(a)+b
            dy(:,a)=dy(:,a)+b*((res(:,i)+res(:,j))/2''')
    edit('              tree=tree+a0*a0\n              total=total+2*a0*a1',
         '''c             Project the commutator on the two ordered colors.
              metric=-pol(1,0)*pol(1,1)+pol(2,0)*pol(2,1)
              do i=0,1
                comm=-gs**2*metric*(1-2*i)/ecm*
     &               (x(1,i)*y(1,i)-x(2,i)*y(2,i))
                cc=comm*(2*gl+res(:,i))
                cc(1)=cc(1)+ggmass*comm/s
                by(0)=by(0)+comm
                by(1)=by(1)-comm
                dy(:,0)=dy(:,0)+cc
                dy(:,1)=dy(:,1)-cc
              enddo
              do i=0,1
                norm=(16*by(i)-2*by(1-i))/3
                tree=tree+norm*by(i)
                total=total+2*norm*dy(:,i)
              enddo''')
    return src
