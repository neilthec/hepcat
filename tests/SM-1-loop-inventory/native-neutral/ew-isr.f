c     Photon radiation from a massive beam at fixed s, in the center of
c     mass. Born final directions are retained in the pair rest frame.
c     FKS supplies xi in the cross section and dphi in the caller.
      subroutine generate_fixed_initial(ic,i,j,s,phi,p,x,m,k,
     &     xmax,xnorm,xi,y,xhat,w,jac,pass)
      implicit none
      integer ic,i,j,l
      double precision s,phi,p(0:3,5),x(2),m(5),k(0:3)
      double precision xmax,xnorm,xi,y,xhat,w,jac
      logical pass,softtest,colltest
      common/sctests/softtest,colltest
      double precision xifix,yfix
      common/cxiyfix/xifix,yfix
      double precision z,r,ln,n(3),plus,minus,stiny,sr,bs,br
      double precision e,q,sh,ch,proj
      double precision,parameter::pi=3.1415926535897932d0
      double precision,parameter::ctiny=@CTINY@
      if(i.ne.5.or.j.lt.1.or.j.gt.2.or.m(j).le.0d0.or.
     &    m(i).ne.0d0.or.(ic.ne.0.and.ic.ne.-100))
     &   error stop 'Expected massive initial leg and photon'
      pass=.true.
      if(softtest.or.colltest)then
         y=1d0-2d0*x(2)**2
         if(yfix.ne.-2d0)y=yfix
         jac=jac*4d0*x(2)
         stiny=0d0
      else
c        Importance sample (1-cos theta)/2 on the beam mass scale.
         r=m(j)**2/s
         ln=log((1d0+r)/(r+ctiny))
         z=(r+ctiny)*exp(ln*x(2))
         y=1d0-2d0*(z-r)
         jac=jac*2d0*ln*z
         stiny=1d-6
      endif
      q=sqrt(max(0d0,(1d0-y)*(1d0+y)))
      n(1)=q*cos(phi)
      n(2)=q*sin(phi)
      n(3)=(3-2*j)*y
      plus=(m(3)+m(4))**2
      minus=(m(3)-m(4))**2
      xmax=1d0-plus/s
      xnorm=xmax
      if(ic.eq.-100)then
         xhat=stiny+(1d0-stiny)*x(1)**2
         if((softtest.or.colltest).and.xifix.ne.-2d0)xhat=xifix
         xi=xhat*xmax
      else
         xi=0d0
      endif
      jac=jac*2d0*x(1)*(1d0-stiny)
      k(0)=sqrt(s)/2d0
      k(1:3)=n*k(0)
      p(:,i)=xi*k
      w=w*s/(4d0*pi)**3
      if(xi.eq.0d0)return
c     dPhi_3 / (xi dxi dy dphi dPhi_2) = s/(4 pi)^3 beta(sr)/beta(s)
      sr=s*(1d0-xi)
      if(sr.le.plus.or.s.le.plus)then
         jac=-102d0
         pass=.false.
         return
      endif
      bs=sqrt((1d0-plus/s)*(1d0-minus/s))
      br=sqrt((1d0-plus/sr)*(1d0-minus/sr))
      w=w*br/bs
      e=(sr+m(3)**2-m(4)**2)/(2d0*sqrt(sr))
      p(0,3)=e
      p(0,4)=sqrt(sr)-e
      p(1:3,3)=p(1:3,3)*sqrt(sr/s)*br/bs
      p(1:3,4)=-p(1:3,3)
c     Boost daughters from the pair rest frame to recoil against photon.
      sh=-xi/(2d0*sqrt(1d0-xi))
      ch=(2d0-xi)/(2d0*sqrt(1d0-xi))
      do l=3,4
         proj=dot_product(n,p(1:3,l))
         p(1:3,l)=p(1:3,l)+n*(sh*p(0,l)+sh**2/(ch+1d0)*proj)
         p(0,l)=ch*p(0,l)+sh*proj
      enddo
      end
