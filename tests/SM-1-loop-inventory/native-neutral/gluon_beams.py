"""Use MadFKS's nonprojected ISR mapping at fixed parton energies.

This is restricted to a private MG5_aMC export. The FKS sectors,
matrix elements, collinear remnants, soft limits and MINT belong to MG.
The caller must still check the subtraction scheme and observable.
"""
from pathlib import Path


def fixed_map(text, massive_partner=False):
    def replace(key, end, new):
        nonlocal text
        if text.count(key) != 1:
            raise ValueError('Unexpected genps_fks.f near '+key)
        a = text.index(key)
        b = text.index(end, a)
        text = text[:a]+new+text[b:]

    replace('         call compute_tau_y_epem(j_fks,', '\n      endif\n\n      return',
"""         if(lpp(1).ne.0.or.lpp(2).ne.0.or.one_body.or.
     &        nexternal.ne.5.or.nincoming.ne.2)
     &        error stop 'Expected fixed partonic scattering'
         call compute_tau_y_epem(nincoming+1,one_body,totmass,stot,
     &        tau_born,ycm_born,ycmhat)""")
    # With no PDF convolution the beam energy stays fixed. Generate
    # radiation before the recoil at srec for initial FKS sisters.
    replace('          use_evpr = .true.\n','\n',
            '          use_evpr = j_fks.gt.nincoming')
    replace('      double precision pborn(0:3,nexternal-1),xp(0:3,nexternal)', '\n',
"""      double precision pborn(0:3,nexternal-1),xp(0:3,nexternal)
      double precision pmass(nexternal)
      common /to_mass/pmass""")
    replace('      pborn(0,1) = sqrt(shat)/2d0', '\nc Boost the momenta',
"""      call mom2cx(sqrt(shat),pmass(1),pmass(2),1d0,0d0,
     &            pborn(0,1),pborn(0,2))
""")
    if massive_partner:
        # A collinear recoil can only correspond to positive incoming
        # energies if srec >= M_other**2. The 4% veto is strictly inside
        # that domain. Keep the soft subtraction normalization consistent.
        start = text.index('      subroutine generate_momenta_initial_noevpr(')
        pos = text.index('c common blocks', start)
        text = text[:pos]+"""      double precision pmass(nexternal)
      common /to_mass/pmass
"""+text[pos:]
        replace('      xiimax=1-tau_born_lower_bound/xbjrk_born(1)/xbjrk_born(2)', '\n',
"""      xiimax=1-max(tau_born_lower_bound*stot,
     &             pmass(3-j_fks)**2)/shat_born
      if(xiimax.le.0.04d0)error stop 'Veto exceeds ISR domain'""")
    return text


def patch(folder, *, massive_partner=False):
    folder = Path(folder).resolve()
    path = folder/'SubProcesses/genps_fks.f'
    if path.is_symlink() or not path.resolve().is_relative_to(folder):
        raise ValueError('Require a private native NLO export')
    path.write_text(fixed_map(path.read_text(), massive_partner))
    # xi is the radiated energy in units of sqrt(s)/2. Only for
    # two massless beams is this exactly 1-z. In the collinear
    # limit (p1+p2-k)^2=m_other^2+z*(s-m_other^2).
    path = folder/'SubProcesses/fks_singular.f'
    if path.is_symlink() or not path.resolve().is_relative_to(folder):
        raise ValueError('Require a private native NLO export')
    text = path.read_text()
    key = '      z = 1d0 - xi_i_fks\n'
    if text.count(key)!=2:
        raise ValueError('Unexpected incoming collinear kernels')
    path.write_text(text.replace(key,
        '      z = 1d0 - xi_i_fks*sqrtshat/(2d0*p(0,j_fks))\n'))
