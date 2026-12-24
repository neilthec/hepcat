"""Fixed incident species in a private MG5_aMC export at a lepton or boson collider."""
from pathlib import Path


def fixed_beams(root):
    """Keep the two initial species when no parton densities are used.

    A massive charged incoming particle may emit a photon, but an initial
    photon splitting to a different incoming particle is a different beam
    experiment. Retain every radiating leg for the requested FKS process.
    Use exclusively on a private generator copy at lpp1=lpp2=0.
    """
    root = Path(root).resolve()
    path = root/'madgraph/fks/fks_base.py'
    if not path.resolve().is_relative_to(root):
        raise ValueError('Require a private FKS source')
    text = path.read_text()
    key = '                for split in splittings:\n                    # find other \'mother\' particles'
    if text.count(key) != 1:
        raise ValueError('Unexpected FKS splitting loop')
    start, comment = key.split('\n')
    path.write_text(text.replace(key, start+"""
                    if not i['state'] and split[0]['id'] != i['id']:
                        continue
"""+comment))


def patch(folder, exponent=13):
    """Enable fixed-energy ISR by a massive leg in a private 2 -> 2 NLO export.

    MadFKS normally assumes beam radiation always changes a PDF fraction.
    Instead generate a two-body recoil at the same incident momenta. Keep
    its partition functions, soft subtraction, eikonal integrals and MINT.
    """
    if exponent not in (12,13,14):
        raise ValueError('Unexpected angular cutoff')
    folder = Path(folder).resolve()
    path = folder/'SubProcesses/genps_fks.f'
    if not path.resolve().is_relative_to(folder):
        raise ValueError('Require a private export')
    text = path.read_text()
    def swap(start, end, replacement):
        nonlocal text
        if text.count(start)!=1:
            raise ValueError('Unexpected genps_fks.f at '+start)
        left = text.index(start)
        right = text.index(end,left)
        text = text[:left]+replacement+'\n'+text[right:]
    swap('         call compute_tau_y_epem(j_fks,', '\n      endif\n\n      return',
"""         call compute_tau_y_epem(nincoming+1,one_body,totmass,stot,
     &        tau_born,ycm_born,ycmhat)""")
    swap('      if (abs(lpp(1)).ne.abs(lpp(2))) then', '\n      if (abs(lpp(1)).ge.1 .and. abs(lpp(2)).ge.1 .and.',
"""      if(lpp(1).ne.0.or.lpp(2).ne.0.or.nexternal.ne.5.or.
     &     nincoming.ne.2.or.one_body)
     &   error stop 'Massive beam map needs fixed 2 -> 2 beams'""")
    swap('         call generate_momenta_initial(icountevts,',
         '         if (.not.pass) goto 112',
"""         shat=shat_born
         sqrtshat=sqrtshat_born
         tau=tau_born
         ycm=ycm_born
         xbjrk(1)=xbjrk_born(1)
         xbjrk(2)=xbjrk_born(2)
         call generate_fixed_initial(icountevts,i_fks,j_fks,shat,
     &        phi_i_fks,xp,x(ixEi),m(1),p_i_fks,xiimax,xinorm,
     &        xi_i_fks,y_ij_fks,xi_i_hat,xpswgt,xjac,pass)""")
    recoil = Path(__file__).with_name('ew-isr.f').read_text()
    path.write_text(text+'\n'+recoil.replace('@CTINY@','5d-'+str(exponent+1)))


PROJECTED_DRIVER = """                  p_born(3,2) = -p_born(3,1)
c                 Enforce exact two-body energy and momentum balance.
                  if(nexternal.ne.5.or.nincoming.ne.2)
     $               error stop 'Expected a two-body Born pair'
                  prambo(0,1) = (energy**2+pmass(3)**2
     $                         -pmass(4)**2)/(2d0*energy)
                  prambo(0,2) = energy-prambo(0,1)
                  prambo(1:3,1) = prambo(1:3,1)
     $               *dsqrt((prambo(0,1)**2-pmass(3)**2)/
     $                  sum(prambo(1:3,1)**2))
                  prambo(1:3,2) = -prambo(1:3,1)
              endif"""


def project_pair(folder):
    """Keep the two-body RAMBO direction and enforce both external shells.

    Only the private pole-check driver is affected. RAMBO's boosted
    second momentum can differ slightly from the negative of the first.
    At high energies the residual can change an on-shell scalar integral
    into an off-shell one before the loop reduction even starts.
    """
    folder = Path(folder).resolve()
    path = folder/'SubProcesses/check_poles.f'
    if not path.resolve().is_relative_to(folder):
        raise ValueError('Require a private pole driver')
    key = '                  p_born(3,2) = -p_born(3,1)\n              endif'
    text = path.read_text()
    if text.count(key)!=1:
        raise ValueError('Unexpected pole driver layout')
    path.write_text(text.replace(key, PROJECTED_DRIVER))


def stable_soft(folder):
    """Keep massive soft invariants even below the generic MG dot floor.

    In MG 3.8.1 kin_functions.f, dot sets |k.p| < 1e-6 to zero. The
    electron squared mass and nearly parallel eikonals can be smaller.
    Evaluate the same on-shell dot product using the two velocities.
    """
    folder = Path(folder).resolve()
    path = folder/'SubProcesses/fks_singular.f'
    if not path.resolve().is_relative_to(folder):
        raise ValueError('Require a private FKS kernel')
    text = path.read_text()
    a = text.index('      subroutine eikonal_reduced(')
    b = text.index('\n      end\n',a)
    eik = text[a:b]
    for old, new, count in [
        ('      external dot\n','      double precision, external :: soft_dot\n',1),
        ('dotnm=dot(pp(0,n),pp(0,m))','''dotnm=soft_dot(pp(0,n),pp(0,m),pmass(n),pmass(m))''',1),
        *[(f'dot{i}i=dot(pp(0,{i}),phat_i_fks)',
           f'dot{i}i=soft_dot(pp(0,{i}),phat_i_fks,pmass({i}),zero)',2)
          for i in ('m','n')]]:
        if eik.count(old)!=count:
            raise ValueError('Unexpected eikonal kernel at '+old)
        eik=eik.replace(old,new)
    path.write_text(text[:a]+eik+text[b:]+SOFT_DOT)


SOFT_DOT = """
c     Same scalar product for on-shell hard and soft momenta, computed
c     without a small-dot floor or cancellation of nearly equal terms.
      double precision function soft_dot(a,b,ma,mb)
      implicit none
      double precision a(0:3),b(0:3),ma,mb,t
      t=b(0)/a(0)
      soft_dot=(t*ma**2+(mb**2+sum((b(1:3)-t*a(1:3))**2))/t)/2d0
      end
"""
