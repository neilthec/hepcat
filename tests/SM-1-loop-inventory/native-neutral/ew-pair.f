c  Local interference for neutral or W+ W- beams producing W+ W-.
c  Reference basis and conventions in charged-boson-madloop.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 s,ecm,ein,k,pout,c,r,pa(0:3)
      real*16 q(0:3,4),a(0:3,4),a0,a1(2),total(2),tree,factor
      integer h1,h2,h3,h4
@INPUTS@
      pa=real(p(:,1),16)+real(p(:,2),16)
      s=pa(0)**2-sum(pa(1:3)**2)
      ecm=sqrt(s)
      ein=(s+ma2-mb2)/(2*ecm)
      k=sqrt(ein**2-ma2)
      pout=sqrt(s/4-mw2)
      c=(ein*ecm/2-real(p(0,1),16)*real(p(0,3),16)
     &  +sum(real(p(1:3,1),16)*real(p(1:3,3),16)))/(k*pout)
      if(abs(c).gt.1.000000001_16)error stop 'EW angle'
      c=min(1._16,max(-1._16,c))
      r=sqrt(1-c*c)
      q(:,1)=(/ein,0._16,0._16,k/)
      q(:,2)=(/ecm-ein,0._16,0._16,-k/)
      q(:,3)=(/-ecm/2,-pout*r,0._16,-pout*c/)
      q(:,4)=(/-ecm/2,pout*r,0._16,pout*c/)
      tree=0
      total=0
      do h1=1,na
        call polarize(1,na,h1,ma2)
        do h2=1,nb
          call polarize(2,nb,h2,mb2)
          do h3=1,3
            call polarize(3,3,h3,mw2)
            do h4=1,3
              call polarize(4,3,h4,mw2)
              a0=0
              a1=0
              if(fourw)then
                call charged_beams
              else
                call neutral_beams
              endif
              tree=tree+a0*a0
              total=total+2*a0*a1
            enddo
          enddo
        enddo
      enddo
      factor=1._16/(na*nb)
      bt=real(tree*factor,8)
      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)
      ct=real(total*factor,8)
      contains
      subroutine polarize(i,n,h,mass2)
      implicit none
      integer i,n,h,hel
      real*16 mass2,mom,root2
      a(:,i)=0
      if(n.eq.1)return
      root2=sqrt(2._16)
      if(n.eq.3.and.h.eq.2)then
        mom=merge(k,pout,i.le.2)
        a(0,i)=mom/sqrt(mass2)
        a(1:3,i)=q(0,i)*q(1:3,i)/(mom*sqrt(mass2))
      else
        hel=merge(-1,1,h.eq.1)
        a(1,i)=-hel*merge(1._16,c,i.le.2)/root2
        a(2,i)=merge(-1,1,i.eq.1.or.i.eq.4)/root2
        if(i.gt.2)a(3,i)=hel*r/root2
      endif
      end subroutine polarize
c  Slot 2 stores Im(y).
      real*16 function dot(u,v)
      implicit none
      real*16 u(0:3),v(0:3)
      dot=u(0)*v(0)-u(1)*v(1)+u(2)*v(2)-u(3)*v(3)
      end function dot
      real*16 function pair(i,j)
      implicit none
      integer i,j
      pair=dot(a(:,i),a(:,j))
      end function pair
      function triple(i,j)result(z)
      implicit none
      integer i,j
      real*16 z(0:3)
      z=pair(i,j)*(q(:,i)-q(:,j))
     & +2*(dot(a(:,i),q(:,j))*a(:,j)-dot(a(:,j),q(:,i))*a(:,i))
      end function triple
      subroutine term(b,shift)
      implicit none
      real*16 b,shift(2)
      a0=a0+b
      a1=a1+b*(wave+shift)
      end subroutine term
      subroutine charged_beams
      implicit none
      integer i,j
      real*16 t(0:3),x,v,b
      b=2*pair(1,4)*pair(2,3)-pair(1,2)*pair(3,4)
     &  -pair(1,3)*pair(2,4)
      call term(g2*b,2*dg)
      do i=2,3
        j=5-i
        t=q(:,1)+q(:,i)
        x=dot(t,t)
        v=dot(triple(1,i),triple(4,j))
        call term(va**2*v/x,2*dva)
        call term(vz**2*v/(x-mz2),2*dvz+dz/(x-mz2))
        call term(-vh**2*pair(1,i)*pair(4,j)/(x-mh2),
     &            2*dvh+dh/(x-mh2))
      enddo
      end subroutine charged_beams
      subroutine neutral_beams
      implicit none
      integer i,j
      real*16 t(0:3),u(0:3),v(0:3),d,z,b
      if(na.eq.1)then
        call term(2*mw2*pair(3,4)/vev**2,dw/mw2-2*dv)
        b=6*mh2*mw2*pair(3,4)/(vev**2*(s-mh2))
        call term(b,dw/mw2-2*dv+(dh+dt)/mh2+dh/(s-mh2))
      else if(nb.eq.1)then
        z=2*mz2*vz*dot(a(:,1),triple(4,3))/(vev*(s-mz2))
        if(na.eq.3)then
          call term(z,dz/mz2-dv+dvz+dz/(s-mz2))
        else
          a1=a1+z*za
        endif
      else
        b=2*pair(1,2)*pair(3,4)-pair(1,3)*pair(2,4)
     &    -pair(1,4)*pair(2,3)
        call term(-ca*cb*b,dca+dcb)
        z=-4*mz2*mw2*pair(1,2)*pair(3,4)/(vev**2*(s-mh2))
        if(na.eq.3.and.nb.eq.3)then
          call term(z,dz/mz2+dw/mw2-2*dv+dh/(s-mh2))
        else if(nb.eq.3)then
          a1=a1+z*za
        endif
      endif
c  Vary charged vector and scalar terms separately.
      do i=3,4
        j=7-i
        t=q(:,1)+q(:,i)
        d=dot(t,t)-mw2
        u=ca*merge(a(:,i),merge(1,-1,i.eq.4)*triple(1,i),na.eq.1)
        v=cb*merge(a(:,j),merge(1,-1,j.eq.4)*triple(2,j),nb.eq.1)
        call term(dot(u,v)/d,dca+dcb+dw/d)
        call term(-dot(u,t)*dot(v,t)/(mw2*d),
     &            dsa+dsb+(dw-dt)/d)
      enddo
      end subroutine neutral_beams
      end subroutine os_ew_shift
