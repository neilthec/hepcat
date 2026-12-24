"""Independent local on-shell and six-flavor MSbar terms for MadFKS gg > gg."""
from pathlib import Path
import sys

import ew

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'checks/gluon-quark-madloop'))
import operators as op


def routine():
    """Return Born and local interference without identical-particle divisor.

    Both use the same spin and color averages as the standalone MadLoop
    check. Terms are expressed in the reduced partonic invariant mass
    and scattering angle. No orientation of the outgoing pair is assumed.
    """
    missing=sum(op.weak.fermions[q][0]**2 for q in 'udcs')
    data=dict(gs=op.GS,alf=op.A,mz2=op.MU**2,missing=missing,
              pole=2*(4*op.GLEG.uv+7*op.A),finite=8*op.GLEG.finite)
    decl='\n'.join(ew.line(name,x) for name,x in data.items())
    return f"""      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      double precision p(0:3,4),mu2,bt,ct(2)
      real*16 s,s13,s14,x,y,b,r
{decl}
      s=2*prod(p(:,1),p(:,2))
      s13=2*prod(p(:,1),p(:,3))
      s14=2*prod(p(:,1),p(:,4))
      x=((s13-s14)/s)**2
      y=4*s13*s14/s**2
      b=9*gs**4*(3+x)**3/(8*y**2)
c     Two-gluon rational mass insertion for the four light UFO slots
c     in s,t,u exchange, contracted with the complete color Born sum.
      r=2*alf*missing*(123+x*(302+x*(52+x*(34+x))))/
     &     (s*y*(3+x)**3)
      bt=b
      ct(2)=pole*b
      ct(1)=b*(finite-16*alf*log(real(mu2,16)/mz2)+r)
      contains
      real*16 function prod(u,v)
      double precision u(0:3),v(0:3)
      prod=u(0)*real(v(0),16)-sum(u(1:3)*real(v(1:3),16))
      end function prod
      end subroutine os_ew_shift
"""


def configure(folder):
    ew._massive.configure_ew(folder,'G','GG',shift=lambda q,beam:routine())
    ew.configure_strong(folder)
    path=folder/'SubProcesses/BinothLHA.f'
    text=path.read_text()
    key='      call os_ew_shift(p,qes2,os_tree,os_ct)'
    if text.count(key)!=1 or float(op.GS)!=1.117:
        raise ValueError('Unexpected strong coupling convention')
    # MadLoop includes the final 1/2! in its weights.
    path.write_text(text.replace(key,key+"""
      os_tree=os_tree*(g/1.117d0)**4/2d0
      os_ct=os_ct*(g/1.117d0)**6/2d0"""))
