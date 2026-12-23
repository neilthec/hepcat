      logical function dummy_cuts(p,istatus,ipdg)
c     Project the first tag into the pair frame with a rotation-free
c     boost. Use the same projected angle at Born and real kinematics.
      implicit none
      include 'nexternal.inc'
      integer istatus(nexternal),ipdg(nexternal)
      double precision p(0:4,nexternal),part(0:3,3),jet(0:3,3)
      double precision pair(0:3),v(3),m,t,energy
      integer i,j,n,njet,which(3),rad
      dummy_cuts=.false.
      n=0
      rad=0
      do i=1,nexternal
         if(istatus(i).ne.1.or.p(0,i).le.0d0)cycle
         if(abs(ipdg(i)).ge.1.and.abs(ipdg(i)).le.6)then
            n=n+1
            if(n.gt.2)stop 'Unexpected extra tag'
            part(:,n)=p(0:3,i)
         else if(ipdg(i).eq.21.or.ipdg(i).eq.22)then
            rad=ipdg(i)
            part(:,3)=p(0:3,i)
         else
            stop 'Unexpected final state'
         endif
      enddo
      if(n.ne.2)return
      pair=part(:,1)+part(:,2)
      m=sqrt(max(0d0,pair(0)**2-sum(pair(1:3)**2)))
      if(m.eq.0d0)return
      v=part(1:3,1)+pair(1:3)*
     $    (sum(pair(1:3)*part(1:3,1))/(pair(0)+m)-part(0,1))/m
      if(v(3)**2.ge.0.64d0*sum(v**2))return
      energy=p(0,1)+p(0,2)
      if(rad.ne.0)then
         if(part(0,3).gt.0.02d0*energy)then
            if(rad.eq.22)return
            do i=1,2
               do j=1,2
                  t=(p(0,i)-part(0,j))**2
     $                     -sum((p(1:3,i)-part(1:3,j))**2)
                  if(t.ge.-0.001d0*energy**2)return
               enddo
            enddo
            call amcatnlo_fastjetppgenkt(part,3,0.6d0,40d0,-1d0,
     $                                   jet,njet,which)
            if(min(which(1),which(2)).le.0)return
            if(which(1).eq.which(2))return
         endif
      endif
      dummy_cuts=.true.
      end
