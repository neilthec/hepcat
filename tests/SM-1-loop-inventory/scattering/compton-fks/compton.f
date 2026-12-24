c     Native local variation with one incoming and one outgoing boson.
c     The field masses, vertices and variations are shared with the
c     two-boson fusion test. Energies and wave functions use this crossing.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 s,ecm,ein,k,pout,cosz,sinz,c,sn,big,small
      real*16 x(2,0:1),y(2,0:1),basis(2),unit(2,2)
      real*16 ea(2,2),eb(2,2),eps(2,2,0:1,0:1)
      real*16 ca,cb,da(2),db(2),z(2),t(2),a0,a1(2)
      real*16 q0,q1,q3,den,b,weight,scalar,res(2,0:1)
      real*16 total(2),tree,factor,sg,pa(0:3),odd,pol(0:3,0:1)
      real*16 metric,corr(2),eout,bi,si,bo,so,mi2,mf2
      real*16 kin(0:3,0:1),rowp(0:3),pair(0:3),epsdot
      real*16 pin(0:3),pend(0:3),xi(2,0:1),xo(2,0:1)
      integer h1,h2,h3,h4,i,j,a,u,v
      logical flip
@INPUTS@
      pa=real(p(:,1),16)+real(p(:,2),16)
      ecm=sqrt(pa(0)**2-sum(pa(1:3)**2))
      mi2=merge(ma2,mb2,lead.eq.1)
      mf2=merge(mb2,ma2,lead.eq.1)
      ein=(ecm**2+mi2-m**2)/(2*ecm)
      eout=(ecm**2+mf2-m**2)/(2*ecm)
      k=sqrt(ein**2-mi2)
      pout=sqrt(eout**2-mf2)
      cosz=(ein*eout-real(p(0,1),16)*real(p(0,first),16)
     & +sum(real(p(1:3,1),16)*real(p(1:3,first),16)))/(k*pout)
      if(abs(cosz).gt.1.000000001_16)error stop 'Compton angle'
      cosz=min(1._16,max(-1._16,cosz))
      sinz=sqrt(1-cosz**2)
      c=sqrt((1+cosz)/2)
      sn=sqrt((1-cosz)/2)
      kin(:,lead-1)=(/ein,0._16,0._16,k/)
      kin(:,2-lead)=(/-eout,-pout*sinz,0._16,-pout*cosz/)
      pair=kin(:,0)+kin(:,1)
      s=pair(0)**2-sum(pair(1:3)**2)
      pin=(/ecm-ein,0._16,0._16,-k/)
      pend=(/ecm-eout,-pout*sinz,0._16,-pout*cosz/)
      rowp=merge(pend,-pin,particle)
      bi=sqrt(ecm-ein+k)
      si=m/bi
      bo=sqrt(ecm-eout+pout)
      so=m/bo
      tree=0
      total=0
      unit=0
      unit(1,1)=1
      unit(2,2)=1
      res(:,0)=zl
      res(:,1)=zr
      do h1=1,na
        call polarization(0,na,h1)
        do h2=1,nb
          call polarization(1,nb,h2)
          epsdot=pair(0)*pol(0,0)-sum(pair(1:3)*pol(1:3,0))
          do h3=-1,1,2
            call state(xi,h3,bi,si,1._16,0._16)
            do h4=-1,1,2
              call state(xo,h4,bo,so,c,sn)
              x=merge(xo,xi,particle)
              y=merge(xi,xo,particle)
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
      factor=1._16/(2*merge(na,nb,lead.eq.1))
      bt=real(tree*factor,8)
      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)
      ct=real(total*factor,8)
      contains
      subroutine state(out,h,large,tiny,co,st)
      integer h
      real*16 out(2,0:1),large,tiny,co,st,spin(2)
      spin=(/-st,co/)
      if(h.lt.0)spin=(/co,st/)
      out(:,0)=spin*merge(tiny,large,h.gt.0)
      out(:,1)=spin*merge(large,tiny,h.gt.0)
      if(.not.particle)out(:,1)=-out(:,1)
      end subroutine state
      subroutine polarization(leg,n,h)
      implicit none
      integer leg,n,h,ch,signc
      real*16 co,st,en,mom
      logical incoming
      incoming=leg.eq.lead-1
      co=merge(1._16,cosz,incoming)
      st=merge(0._16,sinz,incoming)
      en=merge(ein,eout,incoming)
      mom=merge(k,pout,incoming)
      pol(:,leg)=0
      if(n.eq.3.and.h.eq.3)then
        pol(:,leg)=(/mom,en*st,0._16,en*co/)/sqrt(mz2)
      else if(n.ne.1.and.h.eq.1)then
        pol(:,leg)=(/0._16,co,0._16,-st/)
      else if(n.ne.1)then
c       A common phase makes the transverse y projection real.
        pol(2,leg)=1
      endif
@POLARIZATION@
@ENDPOINTS@
