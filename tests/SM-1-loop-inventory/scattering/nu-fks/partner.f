c     W exchange interferes with neutral exchange. After reordering the
c     spinors the charged current contributes to the left coefficient.
c     Its mass term carries m^2/(2 MW^2) in the right coefficient.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 k(0:3),x(0:3),t,s1,u1,wl,wr,z,w,q,gold
      real*16 bl,br,cl,cr,tree,v(2),vl(2),vr(2)
@INPUTS@
      k=real(p(:,1),16)
      x=real(p(:,3),16)
      t=-2*(k(0)*x(0)-sum(k(1:3)*x(1:3)))
      x=real(p(:,2),16)
      s1=2*(k(0)*x(0)-sum(k(1:3)*x(1:3)))
      u1=-s1-t
      wl=merge(s1**2,u1**2,@SAME@)
      wr=merge(u1**2,s1**2,@SAME@)
      q=m2+merge(u1,s1,@SAME@)
      z=g2/(t-mz2)
      w=gw2/(q-mw2)
      gold=w*m2/(2*mw2)
      bl=z*al+w
      br=z*ar+gold
      vl=z*(dal+al*dz/(t-mz2))+w*(dvl+dw/(q-mw2))
      vr=z*(dar+ar*dz/(t-mz2))+gold*(dvr+(dw-dt)/(q-mw2))
      cl=bl*wl+br*m2*t
      cr=br*wr+bl*m2*t
      tree=bl*cl+br*cr
      v=2*(vl*cl+vr*cr)
      v(1)=v(1)+v(2)*log(real(mu2,16)/mz2)
      bt=real(tree,8)
      ct=real(v,8)
      end subroutine os_ew_shift
