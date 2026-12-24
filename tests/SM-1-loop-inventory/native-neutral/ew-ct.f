c  On-shell variation of both neutral endpoints, internal exchanges
c  and external residues. Slots 1 and 2 give finite and single-pole
c  interferences. See checks/neutrino-boson-madloop/pair_terms.py.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 s,ecm,ein,k,pout,cosz,sinz,c,sn,big,small
      real*16 x(2,0:1),y(2,0:1),basis(2),unit(2,2)
      real*16 ea(2,2),eb(2,2),eps(2,2,0:1,0:1)
      real*16 ca,cb,da(2),db(2),z(2),t(2),a0,a1(2)
      real*16 q0,q1,q3,den,b,weight,scalar,res(2,0:1)
      real*16 total(2),tree,factor,sg,pa(0:3),odd,pol(0:3,0:1)
      real*16 metric,corr(2)
      integer h1,h2,h3,h4,i,j,a,u,v
      logical flip
@INPUTS@
      pa=real(p(:,1),16)+real(p(:,2),16)
      s=pa(0)**2-sum(pa(1:3)**2)
      ecm=sqrt(s)
      ein=(s+ma2-mb2)/(2*ecm)
      k=sqrt(ein**2-ma2)
      pout=sqrt(s/4-m**2)
      cosz=(ein*ecm/2-real(p(0,lead),16)*real(p(0,3),16)
     & +sum(real(p(1:3,lead),16)*real(p(1:3,3),16)))/(k*pout)
      if(abs(cosz).gt.1.000000001_16)error stop 'EW angle'
      cosz=min(1._16,max(-1._16,cosz))
      sinz=sqrt(1-cosz**2)
      c=sqrt((1+cosz)/2)
      sn=sqrt((1-cosz)/2)
      big=sqrt(ecm/2+pout)
      small=m/big
      tree=0
      total=0
      unit=0
      unit(1,1)=1
      unit(2,2)=1
      res(:,0)=zl
      res(:,1)=zr
c  na and nb count the polarizations of h (1), A (2) or Z (3).
      do h1=1,na
        call polarization(0,na,h1,ein)
        do h2=1,nb
          call polarization(1,nb,h2,ecm-ein)
          do h3=-1,1,2
            if(h3.eq.1)then
              basis=(/ c,sn /)
              x(:,0)=small*basis
              x(:,1)=big*basis
            else
              basis=(/ -sn,c /)
              x(:,0)=big*basis
              x(:,1)=small*basis
            endif
            do h4=-1,1,2
              if(h4.eq.1)then
                basis=(/ c,sn /)
                y(:,0)=big*basis
                y(:,1)=-small*basis
              else
                basis=(/ -sn,c /)
                y(:,0)=small*basis
                y(:,1)=-big*basis
              endif
              a0=0
              a1=0
              call open_line
              if(na.eq.1.or.nb.eq.3)call scalar_exchange
              if(na.ne.1.and.nb.eq.1)call vector_exchange
              tree=tree+a0*a0
              total=total+2*a0*a1
            enddo
          enddo
        enddo
      enddo
      factor=real(colors,16)/(na*nb)
      bt=real(tree*factor,8)
c  The pole driver may change the scale for its own checks.
      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)
      ct=real(total*factor,8)
      contains
      subroutine polarization(leg,n,h,en)
      implicit none
      integer leg,n,h,ch,signz,signc,hel
      real*16 en
      signz=1-2*leg
      pol(:,leg)=0
      if(n.eq.3.and.h.eq.2)then
        pol(0,leg)=k/sqrt(mz2)
        pol(3,leg)=signz*en/sqrt(mz2)
      else if(n.ne.1)then
        hel=merge(-1,1,h.eq.1)
        pol(1,leg)=-hel/sqrt(2._16)
c  The entry with index 2 stores the imaginary part of the y component.
        pol(2,leg)=-signz/sqrt(2._16)
      endif
      do ch=0,1
        signc=1-2*ch
        eps(1,1,ch,leg)=pol(0,leg)+signc*pol(3,leg)
        eps(2,2,ch,leg)=pol(0,leg)-signc*pol(3,leg)
        eps(1,2,ch,leg)=signc*(pol(1,leg)+pol(2,leg))
        eps(2,1,ch,leg)=signc*(pol(1,leg)-pol(2,leg))
      enddo
      end subroutine polarization
      subroutine endpoint(leg,ch,ival,e,coupling,dc)
      implicit none
      integer leg,ch,ival,n
      real*16 e(2,2),coupling,dc(2)
      n=merge(na,nb,leg.eq.0)
      if(n.eq.1)then
        ival=1-ch
        e=unit
        coupling=m/vev
        dc=(dm-dv+waveh)*coupling
      else
        ival=ch
        e=eps(:,:,ch,leg)
        if(n.eq.2)then
          coupling=eq
          dc=za*gweak*(az(ch)+qsw2)
        else
          coupling=gweak*az(ch)
          dc=gweak*(az(ch)*base+charge*extra)
        endif
      endif
      end subroutine endpoint
      subroutine open_line
      implicit none
c  The 2m^2/den term varies the internal denominator.
      do a=0,1
        q0=(1-2*a)*(ecm/2-ein)
        q1=pout*sinz
        q3=pout*cosz+(2*a-1)*k
        den=q0**2-q1**2-q3**2-m**2
        do i=0,1
          do j=0,1
            call endpoint(a,i,u,ea,ca,da)
            call endpoint(1-a,j,v,eb,cb,db)
            t=matmul(eb,y(:,j))
            flip=u.ne.v
            if(flip)then
              z=m*t
            else
              sg=2*u-1
              z(1)=(q0+sg*q3)*t(1)+sg*q1*t(2)
              z(2)=sg*q1*t(1)+(q0-sg*q3)*t(2)
            endif
            weight=-dot_product(x(:,i),matmul(ea,z))/den
            b=ca*cb*weight
            a0=a0+b
            a1=a1+b*((res(:,i)+res(:,j))/2
     &        +dm*(merge(1,0,flip)+2*m*m/den))
     &        +(da*cb+db*ca)*weight
          enddo
        enddo
      enddo
      end subroutine open_line
      subroutine scalar_exchange
      implicit none
      scalar=dot_product(x(:,0),y(:,1))+dot_product(x(:,1),y(:,0))
      weight=scalar*m/(vev**2*(s-mh2))
      corr=dm-2*dv+(zl+zr)/2+dh/(s-mh2)
      if(na.eq.1)then
        b=-3*mh2*weight
        corr=corr+(dh+dt)/mh2+2*waveh
      else
        metric=pol(0,0)*pol(0,1)-pol(1,0)*pol(1,1)
     &        +pol(2,0)*pol(2,1)-pol(3,0)*pol(3,1)
        b=2*mz2*metric*weight
        if(na.eq.2)then
          a1=a1+b*za
          return
        endif
        corr=corr+dz/mz2+2*wavez
      endif
      a0=a0+b
      a1=a1+b*corr
      end subroutine scalar_exchange
      subroutine vector_exchange
      implicit none
      do i=0,1
        weight=-2*mz2*gweak*dot_product(x(:,i),
     &         matmul(eps(:,:,i,0),y(:,i)))/(vev*(s-mz2))
        b=weight*az(i)
        if(na.eq.2)then
          a1=a1+b*za
        else
          a0=a0+b
          a1=a1+b*(res(:,i)+dz/mz2-dv+base+waveh+dz/(s-mz2))
     &         -weight*charge*ds
        endif
      enddo
      odd=dot_product(x(:,1),y(:,0))-dot_product(x(:,0),y(:,1))
      b=2*gweak*(az(0)-az(1))*m*ecm*pol(0,0)*odd/(vev*(s-mz2))
      if(na.eq.2)then
        a1=a1+b*za
      else
        a0=a0+b
        a1=a1+b*(chi_m-dv+base+waveh+(zl+zr)/2+(dz-dt)/(s-mz2))
      endif
      end subroutine vector_exchange
      end subroutine os_ew_shift
