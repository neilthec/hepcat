      logical function dummy_cuts(p,istatus,ipdg)
c     Project both tagged particles to their common rest frame.
c     The choice of first tag drops out of the absolute cosine.
      implicit none
      include 'nexternal.inc'
      integer istatus(nexternal),ipdg(nexternal),i,n,code
      double precision p(0:4,nexternal),pair(0:3),tag(0:3),m,v(3)
      dummy_cuts=.false.
      n=0
      pair=0d0
      do i=1,nexternal
         if(istatus(i).ne.1.or.p(0,i).le.0d0)cycle
         code=abs(ipdg(i))
         if(code.eq.21.or.code.eq.22)then
            if(p(0,i).gt.0.02d0*(p(0,1)+p(0,2)))return
         else
            if(.not.((code.ge.1.and.code.le.6).or.
     $           (code.ge.11.and.code.le.16).or.code.eq.24))
     $           error stop 'Unrecognized tagged particle'
            tag=p(0:3,i)
            pair=pair+tag
            n=n+1
         endif
      enddo
      if(n.ne.2)return
      m=sqrt(max(0d0,pair(0)**2-sum(pair(1:3)**2)))
      if(m.eq.0d0)return
      v=tag(1:3)+pair(1:3)*
     $    (sum(pair(1:3)*tag(1:3))/(pair(0)+m)-tag(0))/m
      dummy_cuts=v(3)**2.lt.0.64d0*sum(v**2)
      end
