"""Adapt the generated MadFKS kinematics for the massive fixed-beam test.

This is deliberately limited to two-body Born states with a single
radiated photon. Only the generated subprocess tree is edited. Neither
MadLoop nor the Born or real matrix elements are replaced.
"""
from pathlib import Path


def adapt_isr(folder):
    f=folder/'SubProcesses/genps_fks.f'
    code=f.read_text()
    marker='      if (use_evpr) then\n        ! standard mapping'
    patch="""c     At fixed beams massive ISR is soft-only. Keep s fixed and
c     generate the recoiling two-body system directly at s(1-xi).
      if(lpp(1).eq.0.and.lpp(2).eq.0.and.j_fks.le.nincoming
     $ .and.pmass(j_fks).gt.0d0) use_evpr=.false.
"""
    assert code.count(marker)==1
    code=code.replace(marker,patch+marker)
    i=code.index('      ! here we should call generate_momenta_born')
    j=code.index('C in the collinear limit',i)
    code=code[:i]+"""c     Massive 2->2 QED benchmark, centre of mass frame. The
c     underlying Born remains at full energy. The two-body measure
c     at q^2 is lambda^(1/2)/(8 pi q^2) after integration over
c     cos(theta) and azimuth. compute_flux divides by (2 pi)^2.
      m_j_fks=m(j_fks)
      if(nexternal.ne.5.or.nincoming.ne.2.or.m_j_fks.eq.0d0)
     &   error stop 'Invalid fixed-beam mapping'
      m_born(1:4)=m(1:4)
      if (srec.le.(m_born(3)+m_born(4))**2) then
         xjac=-199
         goto 112
      endif
      p_born_l(:,1:2)=pb(:,1:2)
      call mom2cx(sqrtshat,m_born(3),m_born(4),
     &     2d0*x(1)-1d0,2d0*pi*x(2),p_born_l(0,3),p_born_l(0,4))
      p_born(:,:)=p_born_l(:,:)
      p_born_ev(:,:)=p_born_l(:,:)
      p_born_norad(:,:)=p_born_l(:,:)
      call mom2cx(sqrt(srec),m_born(3),m_born(4),
     &     2d0*x(1)-1d0,2d0*pi*x(2),p_born_l(0,3),p_born_l(0,4))
      xpswgt=xpswgt*pi/2d0*
     & dsqrt((1d0-(m_born(3)+m_born(4))**2/srec)*
     &       (1d0-(m_born(3)-m_born(4))**2/srec))
      call boost_born_momenta_noevpr(p_born_l,xp,xi_i_fks,
     &                      i_fks,shat,srec)
"""+code[j:]
    i=code.index('      pborn(0,1) = sqrt(shat)/2d0')
    j=code.index('c Boost the momenta',i)
    code=code[:i]+code[j:]
    f.write_text(code)


    f=folder/'SubProcesses/genps_fks.f'
    code=f.read_text()
    i=code.index('      subroutine generate_tau_y_wrapper')
    j=code.index('      integer ndim_dummy',i)
    code=code[:j]+"""      double precision fixed_masses(nexternal)
      common/to_mass/ fixed_masses
"""+code[j:]
    j=code.index('         call compute_tau_y_epem',i)
    code=code[:j]+"""         if(j_fks.le.nincoming.and.fixed_masses(j_fks).gt.0d0
     $       .and.nexternal.eq.5.and.lpp(1).eq.0.and.lpp(2).eq.0) then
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
    code=code[:j]+"""      xiimax=1d0-(fixed_masses(3)+fixed_masses(4))**2/shat_born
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
