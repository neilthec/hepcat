      logical function dummy_cuts(p,istatus,ipdg)
c     Select hard boson and fermion, inclusively below the radiation veto.
c     Require one hard photon only when the Born tag is a photon.
c     Never identify the unresolved photon by its slot number.
      implicit none
      include 'nexternal.inc'
      integer istatus(nexternal),ipdg(nexternal),i,n,code,nph
      double precision p(0:4,nexternal),pair(0:3),tag(0:3),m,v(3)
      dummy_cuts=.false.
      n=0
      nph=0
      pair=0d0
      do i=1,nexternal
         if(istatus(i).ne.1.or.p(0,i).le.0d0)cycle
         code=abs(ipdg(i))
         if(code.eq.21.or.code.eq.22)then
            if(p(0,i).le.0.02d0*(p(0,1)+p(0,2)))cycle
            if(code.eq.21)return
            nph=nph+1
         else if(.not.((code.ge.1.and.code.le.6).or.
     $        (code.ge.11.and.code.le.16).or.
     $        (code.ge.23.and.code.le.25)))then
            error stop 'Unrecognized Compton tag'
         endif
         tag=p(0:3,i)
         pair=pair+tag
         n=n+1
      enddo
      if(n.ne.2.or.nph.ne.@PHOTONS@)return
      m=sqrt(max(0d0,pair(0)**2-sum(pair(1:3)**2)))
      if(m.eq.0d0)return
      v=tag(1:3)+pair(1:3)*
     $    (sum(pair(1:3)*tag(1:3))/(pair(0)+m)-tag(0))/m
      dummy_cuts=v(3)**2.lt.0.64d0*sum(v**2)
      end
