      logical function dummy_cuts(p,istatus,ipdg)
c     Inclusive anti-kt jets in a gluon-only partonic coefficient.
      implicit none
      include 'nexternal.inc'
      integer istatus(nexternal),ipdg(nexternal),i,n,np,m(nexternal)
      double precision p(0:4,nexternal),part(0:3,nexternal)
      double precision jet(0:3,nexternal),threshold,radius,leading
      parameter (threshold=@SECOND@,leading=@LEAD@)
      parameter (radius=@RADIUS@)
      dummy_cuts=.false.
      np=0
      do i=1,nexternal
         if(istatus(i).ne.1.or.p(0,i).le.0d0)cycle
         if(ipdg(i).ne.21)error stop 'Expected gluon final states'
         np=np+1
         part(:,np)=p(0:3,i)
      enddo
      if(np.lt.2)return
      call amcatnlo_fastjetppgenkt_timed(part,np,radius,threshold,
     $     -1d0,jet,n,m)
      if(n.lt.2)return
      dummy_cuts=maxval(jet(1,1:n)**2+jet(2,1:n)**2).gt.leading**2
      end
