c     The spin sum has diagonal weights (s-m^2)^2 and (u-m^2)^2,
c     interchanged by conjugating precisely one beam. The mixed weight
c     is m^2*t. Initial and final quark color factors cancel.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 k(0:3),x(0:3),t,s1,u1,wl,wr,fc,cl,cr,tree,v(2)
@INPUTS@
      k=real(p(:,1),16)
      x=real(p(:,3),16)
      t=-2*(k(0)*x(0)-sum(k(1:3)*x(1:3)))
      x=real(p(:,2),16)
      s1=2*(k(0)*x(0)-sum(k(1:3)*x(1:3)))
      u1=-s1-t
      wl=merge(s1**2,u1**2,@SAME@)
      wr=merge(u1**2,s1**2,@SAME@)
      fc=(g2/(t-mz2))**2
      cl=al*wl+ar*m2*t
      cr=ar*wr+al*m2*t
      tree=fc*(al*cl+ar*cr)
      v=2*(fc*(dal*cl+dar*cr)+tree*dz/(t-mz2))
      v(1)=v(1)+v(2)*log(real(mu2,16)/mz2)
      bt=real(tree,8)
      ct=real(v,8)
      end subroutine os_ew_shift
