"""Charged-current local variation interfering with neutral exchange."""
from variation import line, terms, HERE


def shift(neutrino, field, order):
    from current_ct import semileptonic
    n, f = neutrino.lower(), field.lower()
    if order!='QED' or f not in ('e','m','l') or n!='n'+f:
        raise ValueError('Require a neutrino and its charged partner')
    _, _, (an, _), (dn, _), _, _ = terms.external_data(n, 'ew', 'physical')
    m, charge, (al, ar), (dl, dr), dm, _ = terms.external_data(f, 'ew', 'physical')
    _, ds2, dz, _, dt, _, pref = terms.constants()
    dg, dw = semileptonic.charged_parameters()
    mw2 = terms.weak.w
    vector = 2*dg+dn+dl
    scalar = vector-dw/mw2+2*dm+dr-dl
    constants = [line(k, v) for k, v in dict(m2=m*m, mz2=terms.Z, mw2=mw2,
        g2=terms.g**2*an, gw2=(terms.weak.e/terms.weak.sw)**2/2, al=al, ar=ar).items()]
    for k, x in dict(dz=dz, dal=al*(pref+dn+dl)-charge*ds2,
                     dar=ar*(pref+dn+dr)-charge*ds2, dw=dw, dt=dt,
                     dvl=vector, dvr=scalar).items():
        constants.append(line(k+'(2)', (x.finite, x.uv+x.ir)))
    same = (neutrino == n) == (field == f)
    return (HERE/'partner.f').read_text().replace('@INPUTS@','\n'.join(constants)).replace(
        '@SAME@', '.true.' if same else '.false.')
