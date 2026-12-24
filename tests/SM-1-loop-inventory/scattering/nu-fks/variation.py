"""Independent local on-shell interference at spacelike momentum transfer."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from inclusive_ct import line, terms


def shift(neutrino, field, order):
    """Emit a local variation for ν f -> ν f, including crossed antiparticles.

    The inactive incident neutrino helicity is included here, matching the
    generated MG denominator. The physical rate compensates this factor once.
    """
    n, f = neutrino.lower(), field.lower()
    if n not in ('ne','nm','nl') or f not in tuple('emludsctb') or f == n[1]:
        raise ValueError('Only distinct pairs connected by a neutral current')
    if order not in ('QCD','QED') or (order=='QCD' and f in 'eml'):
        raise ValueError('Invalid correction order')
    _, _, (an, _), (dn, _), _, _ = terms.external_data(n, 'ew', 'physical')
    m, charge, (al, ar), (dl, dr), _, _ = terms.external_data(
        f, 'qcd' if order=='QCD' else 'ew', 'physical')
    if order=='QCD':
        dn = ds2 = dz = pref = terms.ZERO
    else:
        _, ds2, dz, _, _, _, pref = terms.constants()
    constants = [line(k, v) for k, v in dict(m2=m*m, mz2=terms.Z,
        g2=terms.g**2*an, al=al, ar=ar).items()]
    for k, x in dict(dz=dz, dal=al*(pref+dn+dl)-charge*ds2,
                     dar=ar*(pref+dn+dr)-charge*ds2).items():
        constants.append(line(k+'(2)', (x.finite, x.uv+x.ir)))
    same = (neutrino == n) == (field == f)
    return (HERE/'variation.f').read_text().replace('@INPUTS@','\n'.join(constants)).replace(
        '@SAME@', '.true.' if same else '.false.')
