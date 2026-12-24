      logical function dummy_cuts(p,istatus,ipdg)
c     Sum all photon energies for neutral beams. For charged beams
c     exclude radiative return to the neutral exchange poles.
      implicit none
      include 'nexternal.inc'
      integer istatus(nexternal),ipdg(nexternal),i,n
      double precision p(0:4,nexternal),pair(0:3)
      double precision, parameter :: minimum=@MINIMUM@
      pair=0d0
      n=0
      do i=1,nexternal
         if(istatus(i).ne.1.or.p(0,i).le.0d0)cycle
         if(ipdg(i).eq.22)cycle
         pair=pair+p(0:3,i)
         n=n+1
      enddo
      if(n.ne.2)error stop 'Missing pair'
      dummy_cuts=pair(0)**2-sum(pair(1:3)**2).gt.minimum**2
      end
