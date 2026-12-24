c  Contract the on-shell variations for charged vector beams in the
c  scattering plane. See charged-current-boson-madloop/variation.py.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 s,ecm,ein,k,pout,cosz,sinz,c,sn,bigx,bigy,eout
      real*16 x(2,0:1),y(2,0:1),basis(2),unit(2,2)
      real*16 pa(0:3),ka(0:3),kb(0:3),pf(0:3),ea(0:3),eb(0:3)
      real*16 a0,a1(2),lx(2,0:1),ry(2,0:1),di(2,0:1)
      real*16 dx(2,0:1),dy(2,0:1),total(2),tree,factor
      integer h1,h2,h3,h4
@INPUTS@
      pa=real(p(:,1),16)+real(p(:,2),16)
      s=pa(0)**2-sum(pa(1:3)**2)
      ecm=sqrt(s)
      ein=(s+mw2-mb2)/(2*ecm)
      k=sqrt(ein**2-mw2)
      eout=(s+m*m-n*n)/(2*ecm)
      pout=sqrt(eout**2-m*m)
c  The first daughter is the upper member (its antiparticle for
c  W- and neutral beams) or the fermion for W+ W-.
      cosz=(ein*merge(eout,ecm-eout,orientation.gt.0)
     &     -real(p(0,1),16)*real(p(0,3),16)
     &     +sum(real(p(1:3,1),16)*real(p(1:3,3),16)))/(k*pout)
      if(abs(cosz).gt.1.000000001_16)error stop 'EW angle'
      cosz=min(1._16,max(-1._16,cosz))
      sinz=sqrt(1-cosz**2)
      c=orientation*sqrt((1+orientation*cosz)/2)
      sn=sqrt((1-orientation*cosz)/2)
      bigx=sqrt(eout+pout)
      bigy=sqrt(ecm-eout+pout)
      ka=(/ein,0._16,0._16,k/)
      kb=(/ecm-ein,0._16,0._16,-k/)
      pf=(/eout,orientation*pout*sinz,0._16,orientation*pout*cosz/)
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
        ea=polarization(3,h1,ein,mw2,1)
        do h2=1,nb
          eb=polarization(nb,h2,ecm-ein,mb2,-1)
          do h3=-1,1,2
            if(h3.eq.1)then
              basis=(/ c,sn /)
              x(:,0)=m/bigx*basis
              x(:,1)=bigx*basis
            else
              basis=(/ -sn,c /)
              x(:,0)=bigx*basis
              x(:,1)=m/bigx*basis
            endif
            do h4=-1,1,2
              if(h4.eq.1)then
                basis=(/ c,sn /)
                y(:,0)=bigy*basis
                y(:,1)=-n/bigy*basis
              else
                basis=(/ -sn,c /)
                y(:,0)=n/bigy*basis
                y(:,1)=-bigy*basis
              endif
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
      factor=real(colors,16)/(3*nb)
      bt=real(tree*factor,8)
      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)
      ct=real(total*factor,8)
      contains
      function polarization(npol,h,en,mass2,axis)result(a)
      implicit none
      integer npol,h,axis
      real*16 en,mass2,a(0:3)
      a=0
      if(npol.eq.3.and.h.eq.2)then
        a(0)=k/sqrt(mass2)
        a(3)=axis*en/sqrt(mass2)
      else if(npol.ne.1)then
        a(1)=merge(1,-1,h.eq.1)/sqrt(2._16)
        a(2)=-axis/sqrt(2._16)
      endif
      end function polarization
c  Entry 2 is the imaginary part of the y component.
      real*16 function dot(u,v)
      implicit none
      real*16 u(0:3),v(0:3)
      dot=u(0)*v(0)-u(1)*v(1)+u(2)*v(2)-u(3)*v(3)
      end function dot
      function block(q,ch)result(z)
      implicit none
      real*16 q(0:3),z(2,2)
      integer ch,t
      t=1-2*ch
      z(1,1)=q(0)+t*q(3)
      z(1,2)=t*(q(1)+q(2))
      z(2,1)=t*(q(1)-q(2))
      z(2,2)=q(0)-t*q(3)
      end function block
      function triple()result(z)
      implicit none
      real*16 z(0:3)
      z=dot(ea,eb)*(ka-kb)+2*(dot(ea,kb)*eb-dot(eb,ka)*ea)
      end function triple
      subroutine term(b,shift,i,j)
      implicit none
      integer i,j
      real*16 b,shift(2)
      a0=a0+b
      a1=a1+b*(wa+(lx(:,i)+ry(:,j))/2+shift)
      end subroutine term
      subroutine open_line
      implicit none
      real*16 q(0:3),den,t(2),z(2),ex(2,2),ey(2,2)
      real*16 weight,coef,dcoef(2)
      integer a,i,j
      do a=lo,hi
        q=pf-merge(ka,kb,a.eq.0)
        den=dot(q,q)-mi(a)**2
        do i=0,merge(0,1,a.eq.0.or.lo.eq.hi)
          do j=0,merge(0,1,a.eq.1.or.lo.eq.hi)
            if(a.eq.0)then
              ex=block(ea,0)
              ey=merge(unit,block(eb,j),nb.eq.1)
              coef=cy(j)
              dcoef=dy(:,j)
            else
              ex=merge(unit,block(eb,i),nb.eq.1)
              ey=block(ea,0)
              coef=cx(i)
              dcoef=dx(:,i)
            endif
            t=matmul(ey,y(:,j))
c  The W vertex is left-handed. A scalar endpoint reverses chirality.
            if((i.ne.j).neqv.(nb.eq.1))then
              z=mi(a)*t
              weight=-gw*dot_product(x(:,i),matmul(ex,z))/den
              call term(coef*weight,dg+
     &              di(:,a)*(1+2*mi(a)**2/den),i,j)
            else
              z=matmul(block(q,1),t)
              weight=-gw*dot_product(x(:,i),matmul(ex,z))/den
              call term(coef*weight,dg+
     &              di(:,a)*(2*mi(a)**2/den),i,j)
            endif
            a1=a1+weight*dcoef
          enddo
        enddo
      enddo
      end subroutine open_line
      subroutine neutral_exchange
      implicit none
      real*16 v(0:3),weight,b
      integer i
      v=triple()
      do i=0,1
        weight=-dot_product(x(:,i),matmul(block(v,i),y(:,i)))
        call term(weight*el**2*charge/s,2*de,i,i)
        b=weight*vz*gz/(s-mz2)
        call term(b*az(i),dvz+dgz+dz/(s-mz2),i,i)
        a1=a1-b*charge*ds
        b=vh*m*dot(ea,eb)*dot_product(x(:,i),y(:,1-i))
     &    /(vev*(s-mh2))
        call term(b,dvh+dm-dv+dh/(s-mh2),i,1-i)
      enddo
      end subroutine neutral_exchange
      subroutine charged_exchange
      implicit none
      real*16 v(0:3),weight,b,gold(2)
      if(nb.eq.1)then
        v=cb*ea
      else
        v=-orientation*cb*triple()
      endif
      b=-gw*dot_product(x(:,0),matmul(block(v,0),y(:,0)))/(s-mw2)
      call term(b,dcb+dg+dw/(s-mw2),0,0)
      weight=gw*dot(v,ka+kb)/(mw2*(s-mw2))
      gold=dphi-dv+(dw-dt)/(s-mw2)
      call term(weight*m*dot_product(x(:,1),y(:,0)),gold+dm,1,0)
      call term(-weight*n*dot_product(x(:,0),y(:,1)),gold+dn,0,1)
      end subroutine charged_exchange
      end subroutine os_ew_shift
