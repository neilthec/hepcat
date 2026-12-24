      logical function dummy_cuts(p,istatus,ipdg)
c     Anti-kt jets with E-scheme recombination in the incoming CM.
c     A heavy boson can decay into the crossed quark and another
c     on-shell particle. Exclude that region before jet clustering.
      implicit none
      include 'nexternal.inc'
      integer istatus(nexternal),ipdg(nexternal),i,j,n,np,code,b
      integer nj,loc(nexternal),iq,nph
      double precision p(0:4,nexternal),pair(0:3),tag(0:3),m,v(3)
      double precision part(0:3,nexternal),jet(0:3,nexternal),q(0:3)
      logical quark,heavy
      dummy_cuts=.false.
      np=0
      iq=0
      n=0
      nph=0
      pair=0d0
      do i=1,nexternal
         if(istatus(i).ne.1.or.p(0,i).le.0d0)cycle
         code=abs(ipdg(i))
         quark=code.ge.1.and.code.le.6
         heavy=code.ge.23.and.code.le.25
         do j=1,2
            b=abs(ipdg(j))
            if((quark.and.b.ge.23.and.b.le.25).or.
     $         (heavy.and.b.ge.1.and.b.le.6))then
               q=p(0:3,j)-p(0:3,i)
               if(q(0)**2.ge.sum(q(1:3)**2)@GAP@)return
            endif
         enddo
         if(code.eq.21.or.quark)then
            np=np+1
            part(:,np)=p(0:3,i)
            if(quark)iq=np
         else
            if(code.eq.22)then
               if(p(0,i).le.10d0)cycle
               nph=nph+1
            else if(.not.heavy)then
               error stop 'Unexpected jet tag'
            endif
            pair=pair+p(0:3,i)
            n=n+1
         endif
      enddo
      if(nph.ne.@PHOTONS@.or.np.lt.@JETS@)return
      if((iq.gt.0).neqv.@TAGQUARK@)return
      call amcatnlo_fastjetppgenkt_timed(part,np,0.4d0,10d0,
     $     -1d0,jet,nj,loc)
      if(nj.ne.@JETS@.or.n+nj.ne.2)return
      if(iq.gt.0)then
         if(loc(iq).lt.1.or.loc(iq).gt.nj)return
      endif
      do i=1,nj
         if(sum(jet(1:2,i)**2).le.100d0)return
         pair=pair+jet(:,i)
      enddo
      tag=jet(:,1)
      m=sqrt(max(0d0,pair(0)**2-sum(pair(1:3)**2)))
      if(m.eq.0d0)return
      v=tag(1:3)+pair(1:3)*
     $    (sum(pair(1:3)*tag(1:3))/(pair(0)+m)-tag(0))/m
      dummy_cuts=v(3)**2.lt.0.64d0*sum(v**2)
      end
