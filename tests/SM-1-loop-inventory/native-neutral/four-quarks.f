c     Native massive counterterm at fixed external momenta.
c     b(i), d(:,i) have 2*i powers of the strong coupling.
      subroutine four_shift(p,mu2,gs,bt,ct)
      implicit none
      real*8 p(0:3,4),mu2,gs,bt,ct(2,0:3)
      real*16 w(2,2,4),v(@SIZE@),mom(0:3,4),tot(0:3),s,t
      real*16 gr,mz2,logmu,b(0:2),d(2,0:3),m(4),energy(4)
      real*16 q(4),a(4),r(4),e,cosz,c,sn,f(2),spin(2),scale
      integer i,h
@PARAMETERS@
      mom=real(p,16)
      tot=mom(:,1)+mom(:,2)
      s=tot(0)**2-sum(tot(1:3)**2)
      e=sqrt(s)
      energy(1)=(s+m(1)**2-m(2)**2)/(2*e)
      energy(2)=e-energy(1)
      energy(3)=(s+m(3)**2-m(4)**2)/(2*e)
      energy(4)=e-energy(3)
      q=sqrt(energy**2-m**2)
      cosz=(energy(1)*energy(3)-mom(0,1)*mom(0,3)
     &     +sum(mom(1:3,1)*mom(1:3,3)))/(q(1)*q(3))
      if(abs(cosz).gt.1.000000001_16)error stop 'Born angle'
      cosz=min(1._16,max(-1._16,cosz))
      t=m(1)**2+m(3)**2-2*(energy(1)*energy(3)-q(1)*q(3)*cosz)
      c=sqrt((1+cosz)/2)
      sn=sqrt((1-cosz)/2)
      a=sqrt(energy+q)
      r=m/a
c     Local finite variations are specified at the model Z mass.
      logmu=log(real(mu2,16)/mz2)
      b=0
      d=0
      do h=0,15
        do i=1,4
          spin=(/ 1._16,0._16 /)
          if(i.ge.3)spin=(/ c,sn /)
          if(btest(h,i-1))then
            f=(/ r(i),a(i) /)
            if(mod(i,2).eq.0)f=(/ a(i),-r(i) /)
          else
            spin=(/ -spin(2),spin(1) /)
            f=(/ a(i),r(i) /)
            if(mod(i,2).eq.0)f=(/ r(i),-a(i) /)
          endif
          w(:,1,i)=spin*f(1)
          w(:,2,i)=spin*f(2)
        enddo
@COEFFICIENTS@
      enddo
      scale=(real(gs,16)/gr)**2
      bt=real((b(0)+scale*(b(1)+scale*b(2)))/36,8)
      do i=0,3
        ct(:,i)=real(d(:,i)*scale**i/36,8)
      enddo
      end
