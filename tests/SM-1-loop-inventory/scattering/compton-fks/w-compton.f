c     Local interference for the independent W Compton MadLoop check.
c     ka and kb are the all-incoming bosons of the pair calculation.
c     pf is the outgoing row spinor momentum, crossed for antifermions.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 s,ecm,ein,k,pout,cosz,sinz,c,sn,eout
      real*16 x(2,0:1),y(2,0:1),unit(2,2)
      real*16 pa(0:3),ka(0:3),kb(0:3),pf(0:3),ea(0:3),eb(0:3)
      real*16 a0,a1(2),lx(2,0:1),ry(2,0:1),di(2,0:1)
      real*16 dx(2,0:1),dy(2,0:1),total(2),tree,factor
      real*16 bi,si,bo,so,mi2,mf2,fin,fout,pol(0:3,0:1)
      real*16 kin(0:3,0:1),xi(2,0:1),xo(2,0:1)
      integer h1,h2,h3,h4
@INPUTS@
      pa=real(p(:,1),16)+real(p(:,2),16)
      ecm=sqrt(pa(0)**2-sum(pa(1:3)**2))
      mi2=merge(mw2,mb2,lead.eq.1)
      mf2=merge(mb2,mw2,lead.eq.1)
      fin=merge(n,m,particle)
      fout=merge(m,n,particle)
      ein=(ecm**2+mi2-fin**2)/(2*ecm)
      eout=(ecm**2+mf2-fout**2)/(2*ecm)
      k=sqrt(ein**2-mi2)
      pout=sqrt(eout**2-mf2)
      cosz=(ein*eout-real(p(0,1),16)*real(p(0,first),16)
     & +sum(real(p(1:3,1),16)*real(p(1:3,first),16)))/(k*pout)
      if(abs(cosz).gt.1.000000001_16)error stop 'W Compton angle'
      cosz=min(1._16,max(-1._16,cosz))
      sinz=sqrt(1-cosz**2)
      c=sqrt((1+cosz)/2)
      sn=sqrt((1-cosz)/2)
      kin(:,lead-1)=(/ein,0._16,0._16,k/)
      kin(:,2-lead)=(/-eout,-pout*sinz,0._16,-pout*cosz/)
      ka=kin(:,0)
      kb=kin(:,1)
      s=dot(ka+kb,ka+kb)
      pf=merge((/ecm-eout,-pout*sinz,0._16,-pout*cosz/),
     &         (/ein-ecm,0._16,0._16,k/),particle)
      bi=sqrt(ecm-ein+k)
      si=fin/bi
      bo=sqrt(ecm-eout+pout)
      so=fout/bo
      tree=0
      total=0
      unit=0
      unit(1,1)=1
      unit(2,2)=1
      lx(:,0)=lx0
      lx(:,1)=lx1
      ry(:,0)=ry0
      ry(:,1)=ry1
      dx(:,0)=dx0
      dx(:,1)=dx1
      dy(:,0)=dy0
      dy(:,1)=dy1
      di(:,0)=di0
      di(:,1)=di1
      do h1=1,3
        ea=polarization(0,3,h1,mw2)
        do h2=1,nb
          eb=polarization(1,nb,h2,mb2)
          do h3=-1,1,2
            call state(xi,h3,bi,si,1._16,0._16)
            do h4=-1,1,2
              call state(xo,h4,bo,so,c,sn)
              x=merge(xo,xi,particle)
              y=merge(xi,xo,particle)
              a0=0
              a1=0
              call open_line
              if(lo.eq.hi)then
                call neutral_exchange
              else
                call charged_exchange
              endif
              tree=tree+a0*a0
              total=total+2*a0*a1
            enddo
          enddo
        enddo
      enddo
c     Match native averages here. The report separately restores
c     the single physical state when a neutrino is in the initial pair.
      factor=1._16/(2*merge(3,nb,lead.eq.1))
      bt=real(tree*factor,8)
      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)
      ct=real(total*factor,8)
      contains
      subroutine state(out,h,large,tiny,co,st)
      implicit none
      integer h
      real*16 out(2,0:1),large,tiny,co,st,spin(2)
      spin=(/-st,co/)
      if(h.lt.0)spin=(/co,st/)
      out(:,0)=spin*merge(tiny,large,h.gt.0)
      out(:,1)=spin*merge(large,tiny,h.gt.0)
      if(.not.particle)out(:,1)=-out(:,1)
      end subroutine state
      function polarization(leg,npol,h,mass2)result(a)
      implicit none
      integer leg,npol,h
      real*16 a(0:3),co,st,en,mom,mass2
      logical incoming
      incoming=leg.eq.lead-1
      co=merge(1._16,cosz,incoming)
      st=merge(0._16,sinz,incoming)
      en=merge(ein,eout,incoming)
      mom=merge(k,pout,incoming)
      a=0
      if(npol.eq.3.and.h.eq.3)then
        a=(/mom,en*st,0._16,en*co/)/sqrt(mass2)
      else if(npol.ne.1.and.h.eq.1)then
        a=(/0._16,co,0._16,-st/)
      else if(npol.ne.1)then
c       A common phase makes the transverse y projection real.
        a(2)=1
      endif
      end function polarization
@TERMS@
