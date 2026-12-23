c  Independent OS counterterm interference for the massive EW UFO.
c  This routine evaluates the variations of pair_terms.py directly
c  in the two-body frame.  Slots 1 and 2 contain finite and single
c  pole coefficients, before the sum over final spin and colour.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 s,ecm,ein,k,pout,cosz,sinz,c,sn,big,small
      real*16 x(2,0:1),y(2,0:1),basis(2),unit(2,2)
      real*16 ea(2,2),eb(2,2),eps(2,2,0:1)
      real*16 ca,cb,da(2),db(2),z(2),t(2),a0,a1(2)
      real*16 q0,q1,q3,den,b,weight,scalar,res(2,0:1)
      real*16 total(2),tree,factor,sg,pa(0:3)
      integer h,h3,h4,i,j,a,u,v
      logical flip
@INPUTS@
      pa=real(p(:,1),16)+real(p(:,2),16)
      s=pa(0)**2-sum(pa(1:3)**2)
      ecm=sqrt(s)
      ein=(s+ma2-mh2)/(2*ecm)
      k=sqrt(ein**2-ma2)
      pout=sqrt(s/4-m**2)
      cosz=(ein*ecm/2-real(p(0,1),16)*real(p(0,3),16)
     & +sum(real(p(1:3,1),16)*real(p(1:3,3),16)))/(k*pout)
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
      do h=-photon,photon,2
        do i=0,1
          eps(:,:,i)=0
          sg=1-2*i
          eps(1,2,i)=sg*(-h-1)/sqrt(2._16)
          eps(2,1,i)=sg*(-h+1)/sqrt(2._16)
        enddo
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
c  Vary both endpoints and the internal mass, then add external
c  residues. The factor 2m^2/den differentiates the denominator.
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
     &              +dm*(merge(1,0,flip)+2*m*m/den))
     &              +(da*cb+db*ca)*weight
                enddo
              enddo
            enddo
            if(photon.eq.0)then
              scalar=dot_product(x(:,0),y(:,1))
     &              +dot_product(x(:,1),y(:,0))
              b=-3*mh2*scalar*m/(vev**2*(s-mh2))
              a0=a0+b
              a1=a1+b*(dm-2*dv+(zl+zr)/2+dh/(s-mh2)
     &              +(dh+dt)/mh2+2*waveh)
            else
c  The photon is transverse. Include its mixing with the Z.
              do i=0,1
                b=-2*mz2*gweak*az(i)*dot_product(x(:,i),
     &            matmul(eps(:,:,i),y(:,i)))/(vev*(s-mz2))
                a1=a1+b*za
              enddo
            endif
            tree=tree+a0*a0
            total=total+2*a0*a1
          enddo
        enddo
      enddo
      factor=3._16/(1+photon)
      bt=real(tree*factor,8)
c  The pole test chooses its own scale. Account for the scale
c  factor multiplying the simple pole of each local term.
      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)
      ct=real(total*factor,8)
      contains
      subroutine endpoint(leg,chi,ival,e,coupling,dc)
      implicit none
      integer leg,chi,ival
      real*16 e(2,2),coupling,dc(2)
      if(leg.eq.0.and.photon.eq.1)then
        ival=chi
        e=eps(:,:,chi)
        coupling=eq
        dc=za*gweak*(az(chi)+qsw2)
      else
        ival=1-chi
        e=unit
        coupling=m/vev
        dc=(dm-dv+waveh)*coupling
      endif
      end subroutine endpoint
      end subroutine os_ew_shift
