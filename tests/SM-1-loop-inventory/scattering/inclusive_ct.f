c  Neutral exchange between distinct lepton and charged fermion pairs.
c  The two components of the variation are finite and single pole.
c  See tests/checks/charged-pair-full-madloop/currents.py.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 s,energy,pa(0:3),kin,kout,z,coef,ji(0:3,2),jf(0:3,2)
      real*16 yi,yf,phi,higgs,photon,neutral,xx,zz,v(2),born
      real*16 tree,total(2),fi(2,2),ff(2,2),waves(2)
      integer h1,h2,h3,h4,i,j
@INPUTS@
      pa=real(p(:,1),16)+real(p(:,2),16)
      s=pa(0)**2-sum(pa(1:3)**2)
      energy=sqrt(s)/2
      kin=sqrt(energy**2-mi**2)
      kout=sqrt(energy**2-mf**2)
      z=(s/4-real(p(0,1),16)*real(p(0,3),16)
     &  +sum(real(p(1:3,1),16)*real(p(1:3,3),16)))/(kin*kout)
      if(abs(z).gt.1.000000001_16)error stop 'Pair angle'
      z=min(1._16,max(-1._16,z))
      fi(:,1)=li
      fi(:,2)=ri
      ff(:,1)=lf
      ff(:,2)=rf
      tree=0
      total=0
      do h1=-1,1,2
       do h2=-1,1,2
        call current(mi,kin,h1,h2,1._16,ji,yi)
        do h3=-1,1,2
         do h4=-1,1,2
          call current(mf,kout,h3,h4,z,jf,yf)
          born=0
          v=0
          do i=1,2
           do j=1,2
            waves=fi(:,i)+ff(:,j)
            xx=ji(0,i)*jf(0,j)-sum(ji(1:3,i)*jf(1:3,j))
            photon=xx*e2*qi*qf/s
            zz=xx*g2/(s-mz2)
            neutral=zz*ai(i)*af(j)
            born=born+photon+neutral
            v=v+photon*(2*de+waves)
     &       +neutral*(pref+waves+dz/(s-mz2))
     &       -zz*(qi*af(j)+qf*ai(i))*ds2
           enddo
          enddo
          phi=-s/mz2*g2*sum(ai*ji(0,:))*sum(af*jf(0,:))/(s-mz2)
          higgs=-yi*yf*mi*mf/vev**2/(s-mh2)
          born=born+phi+higgs
          v=v+phi*(common+(dz-dt)/(s-mz2))
     &       +higgs*(common+dh/(s-mh2))
          tree=tree+born**2
          total=total+2*born*v
         enddo
        enddo
       enddo
      enddo
      coef=real(colors,16)/divisor
      bt=real(tree*coef,8)
      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)
      ct=real(total*coef,8)
      contains
      subroutine current(m,k,h,a,c,b,y)
      implicit none
      integer h,a
      real*16 m,k,c,b(0:3,2),y,axis(0:3),big,small,u(2),w(2),sn
      big=sqrt(energy+k)
      small=m/big
      u=(/big,small/)
      if(h.gt.0)u=u(2:1:-1)
      w=(/small,-big/)
      if(a.gt.0)w=-w(2:1:-1)
      sn=sqrt(1-c*c)
      if(h.eq.a)then
       axis=(/1._16,h*sn,0._16,h*c/)
       y=u(1)*w(2)+u(2)*w(1)
      else
       axis=(/0._16,c,real(h,16),-sn/)
       y=0
      endif
      b(:,1)=u(1)*w(1)*axis
      b(:,2)=-u(2)*w(2)*axis
      b(0,2)=-b(0,2)
      end subroutine current
      end subroutine os_ew_shift
