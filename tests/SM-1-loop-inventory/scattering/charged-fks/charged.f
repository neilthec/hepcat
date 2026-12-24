c     Native MG local variation at fixed physical s,t. Spin and momentum
c     directions are independent of the direction along each open line.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 r(0:3),s,t,ea,eb,k,co,sn,born,tree,total(2),v(2)
      real*16 a(2,2),b(2,2),c(2,2),d(2,2),fa(2,2),fb(2,2)
      integer i,j,h,l
@DECLARATIONS@@INPUTS@
      r=real(p(:,1),16)+real(p(:,2),16)
      s=r(0)**2-sum(r(1:3)**2)
      r=real(p(:,1),16)-real(p(:,3),16)
      t=r(0)**2-sum(r(1:3)**2)
      ea=(s+ma**2-mb**2)/(2*sqrt(s))
      eb=sqrt(s)-ea
      k=sqrt(ea**2-ma**2)
      if(t.ge.0.or.t.lt.-4*k*k*1.000000001_16)
     &   error stop 'Charged transfer angle'
      sn=min(1._16,sqrt(-t)/(2*k))
      co=sqrt(1-sn**2)
      fa(:,1)=la
      fa(:,2)=ra
      fb(:,1)=lb
      fb(:,2)=rb
      tree=0
      total=0
      do i=-1,1,2
       do j=-1,1,2
        a=spin(i,sa,1._16,0._16,ea,ma)
        b=spin(j,sb,0._16,1._16,eb,mb)
        do h=-1,1,2
         do l=-1,1,2
          c=spin(h,sa,co,sn,ea,ma)
          d=spin(l,sb,-sn,co,eb,mb)
          call exchange(merge(c,a,sa.gt.0),merge(a,c,sa.gt.0),
     &                  merge(d,b,sb.gt.0),merge(b,d,sb.gt.0))
@EXCHANGE@          tree=tree+born**2
          total=total+2*born*v
         enddo
        enddo
       enddo
      enddo
c     Color multiplicity of the outgoing quark cancels the incoming one.
      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)
      bt=real(tree/@DIVISOR@,8)
      ct=real(total/@DIVISOR@,8)
      contains
      function spin(helicity,sg,cs,ss,e,m)
      integer helicity,sg
      real*16 cs,ss,e,m,spin(2,2),big,small,axis(2)
      big=sqrt(e+k)
      small=m/big
      axis=(/cs,ss/)
      if(helicity.lt.0)axis=(/-ss,cs/)
      spin(:,1)=axis*merge(big,small,helicity.lt.0)
      spin(:,2)=sg*axis*merge(small,big,helicity.lt.0)
      end function spin
      function scalar(u,y,sg)
      integer sg
      real*16 u(2,2),y(2,2),scalar
      scalar=dot_product(u(:,1),y(:,2))+sg*dot_product(u(:,2),y(:,1))
      end function scalar
      subroutine exchange(u,y,f,g)
      real*16 u(2,2),y(2,2),f(2,2),g(2,2)
      real*16 xx,ph,zz,zn,legs(2),chi,hh
      integer m,n
      born=0
      v=0
      do m=1,2
       do n=1,2
        xx=2*dot_product(u(:,m),g(:,n))*dot_product(f(:,n),y(:,m))
        if(m.eq.n)xx=2*dot_product(u(:,m),y(:,m))*
     &                       dot_product(f(:,n),g(:,n))-xx
        ph=xx*e2*qa*qb/t
        zz=xx*gz2/(t-mz2)
        zn=zz*az(m)*bz(n)
        legs=fa(:,m)+fb(:,n)
        born=born+ph+zn
        v=v+ph*(2*de+legs)+zn*(pref+legs+dz/(t-mz2))
     &                    -zz*(qa*bz(n)+qb*az(m))*ds2
       enddo
      enddo
      chi=4*(az(1)-az(2))*(bz(1)-bz(2))*ma*mb/vev**2*
     &   scalar(u,y,-1)*scalar(f,g,-1)/(t-mz2)
      hh=-ma*mb/vev**2*scalar(u,y,1)*scalar(f,g,1)/(t-mh2)
      born=born+chi+hh
      v=v+chi*(common+(dz-dt)/(t-mz2))+hh*(common+dh/(t-mh2))
      end subroutine exchange
      end subroutine os_ew_shift
