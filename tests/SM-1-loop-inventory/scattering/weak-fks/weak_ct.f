c     Real local interference for flavor-changing transfer via W.
c     The incoming color averages cancel the final color sums. Native
c     MadFKS averages two spins per beam, including (anti)neutrinos.
      subroutine os_ew_shift(p,mu2,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,bt,ct(2)
      real*16 s,t,r(0:3),e(4),q(4),a(4),b(4),z,c,sn
      real*16 w(2,2,4),dir(2),fl,fr,v,left(2),right(2)
      real*16 tree,total(2),born,h,delta(2),ys,local(2,4)
      integer i,j,k,spin
@INPUTS@
      r=real(p(:,1),16)+real(p(:,2),16)
      s=r(0)**2-sum(r(1:3)**2)
      r=real(p(:,1),16)-real(p(:,first),16)
      t=r(0)**2-sum(r(1:3)**2)
      e(1)=(s+m(1)**2-m(2)**2)/(2*sqrt(s))
      e(2)=sqrt(s)-e(1)
      e(3)=(s+m(3)**2-m(4)**2)/(2*sqrt(s))
      e(4)=sqrt(s)-e(3)
      q=sqrt(e**2-m**2)
      z=(t-m(1)**2-m(3)**2+2*e(1)*e(3))/(2*q(1)*q(3))
      if(abs(z).gt.1.000000001_16)error stop 'W transfer angle'
      c=sqrt(max(0._16,(1+z)/2))
      sn=sqrt(max(0._16,(1-z)/2))
      a=sqrt(e+q)
      b=m/a
      tree=0
      total=0
      local(:,1)=d1
      local(:,2)=d2
      local(:,3)=d3
      local(:,4)=d4
      h=gw2/(t-mw2)
      do spin=0,15
       do i=1,4
        dir=(/1._16,0._16/)
        if(i.ge.3)dir=(/c,sn/)
        if(btest(spin,i-1))then
          fl=b(i)
          fr=a(i)
        else
          dir=(/-dir(2),dir(1)/)
          fl=a(i)
          fr=b(i)
        endif
        if(mod(i,2).eq.0)then
          w(:,1,i)=fr*dir
          w(:,2,i)=fl*sg(i)*dir
        else
          w(:,1,i)=fl*dir
          w(:,2,i)=fr*sg(i)*dir
        endif
       enddo
c      Orient each row and column according to charge flow. The mass
c      products keep separate local variations on the two currents.
       v=2*(dot(u,1,x,1)*dot(y,1,l,1)-dot(u,1,l,1)*dot(y,1,x,1))
       left=(/m(x)*dot(u,1,x,2),-m(u)*dot(u,2,x,1)/)
       right=(/m(y)*dot(y,2,l,1),-m(l)*dot(y,1,l,2)/)
       born=v
       delta=v*(wvec+dw/(t-mw2))
       do j=1,2
        do k=1,2
         ys=-left(j)*right(k)/mw2
         born=born+ys
         delta=delta+ys*(wvec-dw/mw2+(dw-dt)/(t-mw2)+
     &                      local(:,jl(j))+local(:,kr(k)))
        enddo
       enddo
       tree=tree+born**2
       total=total+2*born*delta
      enddo
      bt=real(tree*h*h/4,8)
      total(1)=total(1)+total(2)*log(real(mu2,16)/mz2)
      ct=real(total*h*h/4,8)
      contains
      function dot(i1,j1,i2,j2)
      integer i1,j1,i2,j2
      real*16 dot
      dot=dot_product(w(:,j1,i1),w(:,j2,i2))
      end function dot
      end
