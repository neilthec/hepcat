"""On-shell electroweak counterterms for the independent MadFKS calculation.

Use an external lepton-antilepton current producing a distinct pair by
neutral exchange. The coefficients come from the independent reference
subtractions. No HEPCAT amplitude, event weight or fitted number enters here.
"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'checks/neutrino-boson-madloop'))
import pair_terms as terms


def line(name, x):
    def scalar(value):
        return terms.mp.nstr(terms.mp.re(value), 30, strip_zeros=False) + '_16'
    if isinstance(x, tuple):
        return (f'      real*16, parameter :: {name}=(/\n'
                f'     & {scalar(x[0])},\n     & {scalar(x[1])} /)')
    return f'      real*16, parameter :: {name}=\n     & {scalar(x)}'


def routine(beam, field, order="QED"):
    """Emit os_ew_shift(p,mu2,tree,ct) for any allowed two-body kinematics."""
    if (beam not in ('ne', 'nm', 'nl', 'e', 'm', 'l') or
            field not in tuple('emludscbt') or beam.endswith(field)):
        raise ValueError('Require two distinct pairs without charged-current exchange')
    if order not in ("QED","QCD") or (order=="QCD" and field not in "udscbt"):
        raise ValueError("Require a colored final pair for the strong correction")
    mi, qi, ai, (li, ri), di, _ = terms.external_data(beam, 'ew', 'physical')
    mf, qf, af, (lf, rf), df, _ = terms.external_data(field, 'qcd' if order=='QCD' else 'ew', 'physical')
    de, ds2, dz, dh, dt, dv, pref = terms.constants()
    # No strong variation of a lepton, electroweak input or exchanged boson
    # at this order. Keep the quark residues and its Yukawa variation.
    if order=="QCD":
        li=ri=di=de=ds2=dz=dh=dt=dv=pref=terms.ZERO
    decl = [f'      integer, parameter :: colors={1 if field in "eml" else 3}',
            '      integer, parameter :: divisor=4']
    for name, x in dict(mi=mi, mf=mf, qi=qi, qf=qf, mz2=terms.Z,
                        mh2=terms.H, vev=terms.V, g2=terms.g**2,
                        e2=terms.weak.e**2).items():
        decl.append(line(name, x))
    decl.append(line('ai(2)', tuple(ai)))
    decl.append(line('af(2)', tuple(af)))
    for name, x in dict(li=li, ri=ri, lf=lf, rf=rf, common=di+df-2*dv+(li+ri+lf+rf)/2,
                        de=de, ds2=ds2, dz=dz, dh=dh, dt=dt, pref=pref).items():
        decl.append(line(name+'(2)', (x.finite, x.uv+x.ir)))
    return (HERE/'inclusive_ct.f').read_text().replace('@INPUTS@', '\n'.join(decl))
