c  Local terms for charged-current s exchange, identical charged leptons
c  and a neutrino pair producing the charged members of its own doublet.
c  Keep the full spin sum including interference of s and t exchange.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 s,t,r(0:3),ea,ec,ka,kc,x,co,sn,z
      real*16 a(2,2),b(2,2),c(2,2),d(2,2),fa(2,2),fc(2,2)
      real*16 tree,total(2),born,v(2),wv,wu,wd
      integer i,j,k,l
@INPUTS@
      r=real(p(:,1),16)+real(p(:,2),16)
      s=r(0)**2-sum(r(1:3)**2)
      r=real(p(:,1),16)-real(p(:,first),16)
      t=r(0)**2-sum(r(1:3)**2)
      z=sqrt(s)
      ea=(s+ma**2-mb**2)/(2*z)
      ec=(s+mc**2-md**2)/(2*z)
      ka=sqrt(ea**2-ma**2)
      kc=sqrt(ec**2-mc**2)
      x=(t-ma**2-mc**2+2*ea*ec)/(2*ka*kc)
      if(abs(x).gt.1.000000001_16)error stop 'Weak current angle'
      co=sqrt(max(0._16,(1+x)/2))
      sn=sqrt(max(0._16,(1-x)/2))
      fa(:,1)=la
      fa(:,2)=ra
      fc(:,1)=lc
      fc(:,2)=rc
      tree=0
      total=0
      do i=-1,1,2
       do j=-1,1,2
        a=spin(i,1,1._16,0._16,ea,ka,ma)
        b=spin(j,-1,1._16,0._16,z-ea,ka,mb)
        do k=-1,1,2
         do l=-1,1,2
          c=spin(k,1,co,sn,ec,kc,mc)
          d=spin(l,-1,co,sn,z-ec,kc,md)
          born=0
          v=0
          if(mode.eq.0)then
c          q.J(in)=-mb (b_R a_L)
c          q.J(out)=mc (c_R d_L) - md (c_L d_R)
           wv=vector(b,a,c,d,1,1)
           wu=mb*mc*dot_product(b(:,2),a(:,1))*
     &        dot_product(c(:,2),d(:,1))/mw2
           wd=-mb*md*dot_product(b(:,2),a(:,1))*
     &        dot_product(c(:,1),d(:,2))/mw2
           call charged(s)
          else
           call neutral(b,a,c,d,s,1)
           if(mode.eq.1)then
            call neutral(c,a,b,d,t,-1)
           else
            wv=-vector(c,a,b,d,1,1)
            wu=mc*md*dot_product(c(:,2),a(:,1))*
     &         dot_product(b(:,1),d(:,2))/mw2
            wd=0
            call charged(t)
           endif
          endif
          tree=tree+born**2
          total=total+2*born*v
         enddo
        enddo
       enddo
      enddo
c     The native Born code uses denominator 4 including neutrino beams.
      bt=real(tree*colors/4,8)
      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)
      ct=real(total*colors/4,8)
      contains
      function spin(h,sg,cs,ss,e,q,m)
      integer h,sg
      real*16 cs,ss,e,q,m,spin(2,2),big,small,dir(2)
      big=sqrt(e+q)
      small=m/big
      dir=(/cs,ss/)
      if(h.lt.0)dir=(/-ss,cs/)
      spin(:,1)=dir*merge(big,small,h*sg.lt.0)
      spin(:,2)=sg*dir*merge(small,big,h*sg.lt.0)
      end function spin
      function vector(u,y,f,g,h,n)
      integer h,n
      real*16 u(2,2),y(2,2),f(2,2),g(2,2),vector
      vector=2*dot_product(u(:,h),g(:,n))*dot_product(f(:,n),y(:,h))
      if(h.eq.n)vector=2*dot_product(u(:,h),y(:,h))*
     &   dot_product(f(:,h),g(:,h))-vector
      end function vector
      function scalar(u,y,sg)
      integer sg
      real*16 u(2,2),y(2,2),scalar
      scalar=dot_product(u(:,1),y(:,2))+sg*dot_product(u(:,2),y(:,1))
      end function scalar
      subroutine charged(q)
      real*16 q,h
      h=gw2/(q-mw2)
      born=born+h*(wv+wu+wd)
      v=v+h*(wv*(wvec+dw/(q-mw2))+wu*wup+wd*wdn
     &                  +(wu+wd)*(dw-dt)/(q-mw2))
      end subroutine charged
      subroutine neutral(u,y,f,g,q,sg)
      integer sg,h,n
      real*16 u(2,2),y(2,2),f(2,2),g(2,2),q
      real*16 xx,ph,zz,zn,legs(2),chi,hh
      do h=1,2
       do n=1,2
        xx=sg*vector(u,y,f,g,h,n)
        ph=xx*e2*qa*qc/q
        zz=xx*gz2/(q-mz2)
        zn=zz*az(h)*cz(n)
        legs=fa(:,h)+fc(:,n)
        born=born+ph+zn
        v=v+ph*(2*de+legs)+zn*(pref+legs+dz/(q-mz2))
     &                    -zz*(qa*cz(n)+qc*az(h))*ds2
       enddo
      enddo
      chi=sg*(ma/vev)**2*scalar(u,y,-1)*scalar(f,g,-1)/(q-mz2)
      hh=-sg*(ma/vev)**2*scalar(u,y,1)*scalar(f,g,1)/(q-mh2)
      born=born+chi+hh
      v=v+chi*(common+(dz-dt)/(q-mz2))+hh*(common+dh/(q-mh2))
      end subroutine neutral
      end subroutine os_ew_shift
