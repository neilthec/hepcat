      logical function dummy_cuts(p,istatus,ipdg)
c     Native MadFKS user cut on two separated, massive tagged jets.
c     Cluster the heavy quarks and any gluon together using fjcore.
      implicit none
      include 'nexternal.inc'
      integer istatus(nexternal),ipdg(nexternal)
      double precision p(0:4,nexternal)
      double precision part(0:3,nexternal),jet(0:3,nexternal)
      integer ids(nexternal),which(nexternal),n,njet,i,j,tag
      dummy_cuts=.false.
      n=0
      do i=1,nexternal
         if(istatus(i).eq.1.and.p(0,i).gt.0d0)then
            n=n+1
            part(:,n)=p(0:3,i)
            ids(n)=abs(ipdg(i))
         endif
      enddo
      if(n.lt.2)return
      call amcatnlo_fastjetppgenkt(part,n,0.4d0,40d0,-1d0,
     $                              jet,njet,which)
      tag=0
      do i=1,n
         if(ids(i).ge.1.and.ids(i).le.6)then
            j=which(i)
            if(j.le.0.or.j.eq.tag)return
            if(jet(3,j)**2.ge.0.64d0*sum(jet(1:3,j)**2))return
            if(tag.gt.0)then
               dummy_cuts=.true.
               return
            endif
            tag=j
         endif
      enddo
      end
