"""Adapt the generated MadFKS kinematics for the massive fixed-beam test.

This covers two- to five-body Born states with one radiated photon.
Only the generated subprocess tree is edited. MadLoop and the Born
and real matrix elements are left untouched.
"""

# Recursive factorization of the invariant phase space without (2 pi)
# factors, as expected by MadFKS compute_flux. There are r-2 invariant
# masses and 2(r-1) angles for r Born final legs. The two-body limit
# reproduces the original fixed-beam test.
RECOIL = """
      subroutine fixed_decay(x,n,energy,m,p,w)
      implicit none
      integer n,i,k
      double precision x(99),energy,m(n),p(0:3,n),w
      double precision q(0:3),v(0:3),r(0:3),e,slo,shi,b,t,f
      double precision pi
      parameter(pi=3.1415926535897932d0)
      q=0d0
      q(0)=energy
      e=energy
      w=1d0
      k=1
      do i=n,4,-1
         if (i.gt.4) then
            slo=sum(m(3:i-1))**2
            shi=(e-m(i))**2
            b=sqrt(slo+x(k)*(shi-slo))
            k=k+1
            w=w*(shi-slo)
         else
            b=m(3)
         endif
         if (e.le.m(i)+b) then
            w=0d0
            return
         endif
         call mom2cx(e,m(i),b,2d0*x(k)-1d0,2d0*pi*x(k+1),v,r)
         k=k+2
         w=w*(pi/2d0)*sqrt((1d0-((m(i)+b)/e)**2)
     &                    *(1d0-((m(i)-b)/e)**2))
c        Boost each daughter from its parent's rest frame into the
c        common rest frame of the recoiling Born system.
         t=dot_product(q(1:3),v(1:3))
         f=(v(0)+t/(q(0)+e))/e
         p(0,i)=(q(0)*v(0)+t)/e
         p(1:3,i)=v(1:3)+q(1:3)*f
         q=q-p(:,i)
         e=b
      enddo
      p(:,3)=q
      end
"""



def adapt_isr(folder, isotropic_born=False):
    f=folder/'SubProcesses/genps_fks.f'
    code=f.read_text()
    marker='      if (use_evpr) then\n        ! standard mapping'
    patch="""c     At fixed beams massive ISR is soft-only. Keep s fixed and
c     generate the recoiling Born system directly at s(1-xi).
      if(lpp(1).eq.0.and.lpp(2).eq.0.and.j_fks.le.nincoming
     $ .and.pmass(j_fks).gt.0d0) use_evpr=.false.
"""
    assert code.count(marker)==1
    code=code.replace(marker,patch+marker)
    i=code.index('      ! here we should call generate_momenta_born')
    j=code.index('C in the collinear limit',i)
    code=code[:i]+"""c     Massive fixed beams. Apply the same decay coordinates at
c     full energy and at the recoil invariant before boosting.
      m_j_fks=m(j_fks)
      if(nexternal.lt.5.or.nexternal.gt.8.or.nincoming.ne.2
     &   .or.i_fks.ne.nexternal.or.m_j_fks.eq.0d0)
     &   error stop 'Invalid fixed-beam mapping'
      m_born(:)=m(1:nexternal-1)
      if (srec.le.sum(m_born(3:))**2) then
         xjac=-199
         goto 112
      endif
      p_born_l(:,1:2)=pb(:,1:2)
      call fixed_decay(x,nexternal-1,sqrtshat,m_born,
     &                 p_born_l,fixed_weight)
      if(fixed_weight.le.0d0) then
         xjac=-199
         goto 112
      endif
      p_born(:,:)=p_born_l(:,:)
      p_born_ev(:,:)=p_born_l(:,:)
      p_born_norad(:,:)=p_born_l(:,:)
      call fixed_decay(x,nexternal-1,sqrt(srec),m_born,
     &                 p_born_l,fixed_weight)
      if(fixed_weight.le.0d0) then
         xjac=-199
         goto 112
      endif
      xpswgt=xpswgt*fixed_weight
      call boost_born_momenta_noevpr(p_born_l,xp,xi_i_fks,
     &                      i_fks,shat,srec)
"""+code[j:]
    i=code.index('      subroutine generate_noevpr_kinematics')
    j=code.index('      double precision xjac0',i)
    code=code[:j]+"      double precision fixed_weight\n"+code[j:]+RECOIL
    i=code.index('      pborn(0,1) = sqrt(shat)/2d0')
    j=code.index('c Boost the momenta',i)
    code=code[:i]+code[j:]
    token='      p_i_fks_red(0:3) = p_i_fks(0:3) / (dsqrt(shat)/2d0*xi_i_fks)'
    assert code.count(token)==1
    code=code.replace(token,"""      p_i_fks_red=0d0
      if (xi_i_fks.gt.0d0)
     &    p_i_fks_red=p_i_fks/(dsqrt(shat)/2d0*xi_i_fks)""")
    if isotropic_born:
        # The fixed-beam QED model has no resonances. Give every channel
        # the same full support in the Born variables. The native channel
        # weights, partition into FKS sectors and radiation maps are intact.
        i=code.index('      subroutine generate_momenta_born(')
        j=code.index('c Start by generating all the invariant masses',i)
        k=code.index('      do i=1,nexternal-1',code.index('c  Now I have the Born momenta',j))
        code=code[:j]+"""      call fixed_decay(x,nexternal-1,sqrtshat_born,
     &                 m(1),pb(0,1),xpswgt0)
      if (xpswgt0.le.0d0) then
         xjac0=-141
         return
      endif
"""+code[k:]

    i=code.index('      subroutine generate_tau_y_wrapper')
    j=code.index('      integer ndim_dummy',i)
    code=code[:j]+"""      double precision fixed_masses(nexternal)
      common/to_mass/ fixed_masses
"""+code[j:]
    j=code.index('         call compute_tau_y_epem',i)
    code=code[:j]+"""         if(j_fks.le.nincoming.and.fixed_masses(j_fks).gt.0d0
     $       .and.lpp(1).eq.0.and.lpp(2).eq.0) then
            tau_born=1d0
            ycm_born=0d0
            ycmhat=0d0
            return
         endif
"""+code[j:]
    i=code.index('      subroutine generate_momenta_initial_noevpr')
    j=code.index('      integer icountevts',i)
    code=code[:j]+"""      double precision fixed_masses(nexternal)
      common/to_mass/ fixed_masses
"""+code[j:]
    j=code.index('      xiimax=1-tau_born_lower_bound',i)
    k=code.index('      xinorm=xiimax',j)
    code=code[:j]+"""      xiimax=1d0-sum(fixed_masses(3:nexternal-1))**2/shat_born
"""+code[k:]
    f.write_text(code)

    d=folder/'SubProcesses'
    for fname,count in [('fks_Sij.f',2),('fks_singular.f',4)]:
        f=d/fname
        s=f.read_text()
        for name in ('xmom','pp','p'):
            token='2d0*dot(%s(0,1),%s(0,2))'%(name,name)
            t='(%s(0,1)+%s(0,2))**2-sum((%s(1:3,1)+%s(1:3,2))**2)'%(name,name,name,name)
            s=s.replace(token,t)
        assert s.count('0,2))**2-sum((')==count
        f.write_text(s)
