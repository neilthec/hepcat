"""External massive on-shell shifts for Z decays to neutrinos."""
from functools import lru_cache
import on_shell

ct = on_shell.ww.ct
mp = ct.mp
weak = on_shell.weak
R = mp.mpf


def closed(p, pole):
    """Closed doublets, including the real transverse Z residue."""
    e, w, z, _, mu2 = ct.parameters(p)
    cw2, sw2 = w/z, 1-w/z
    de, dw, dz, _, _ = ct.constants(p, pole)
    dc = (dw/w-dz/z)/2
    ds = -cw2*dc/sw2

    def sigma(s):
        result = R(0)
        for mass2, t3, charge, colors in ct.species(p):
            B, J, K = ct.moments(mass2, mass2, s, mu2, pole)
            vector = e**2*(t3/2-charge*sw2)**2/(sw2*cw2)
            axial = e**2*(t3/2)**2/(sw2*cw2)
            result += 8*colors*weak.C*((vector+axial)*s*(J-K)-axial*mass2*B)
        return result

    if abs(sigma(z)-dz) > R('1e-30'):
        raise ValueError('Inconsistent Z pole shift')
    return de/e-dc-ds-mp.diff(sigma, z)/2


@lru_cache(None)
def common(scale):
    p = on_shell.ww.physical.inputs()
    p['MU_R'] *= scale
    linear = weak.Bosons(weak.mz, weak.mw, weak.mh, 4*mp.pi/weak.e**2, weak.mz*scale)
    c = linear.counterterms()
    shift = c['de_over_e']-c['ds_over_s']-c['dc_over_c']+c['dZ_ZZ']/2
    return shift+weak.Terms(closed(p, True), 0, closed(p, False))


@lru_cache(None)
def counterterm(mass, scale):
    """One full left-handed field variation for the two neutrino ends."""
    field = weak.Terms()
    mu2 = weak.z*scale**2
    for a, b, charge2 in [(R(0), weak.z, weak.e**2/(4*weak.sw**2*weak.cw**2)),
                          (R(mass)**2, weak.w, weak.e**2/(2*weak.sw**2))]:
        # Shift the fermion momentum at the massless external pole.
        # The factor 2-D from the spin trace contributes +2 times the UV part.
        moment = weak.Terms(R(1)/2, 0, mp.quad(
            lambda x: x*mp.log(mu2/((1-x)*a+x*b)), [0, 1]))
        field += weak.C*charge2*(-(2+a/b)*moment+2*moment.uv)
    total = common(scale)+field
    if total.ir != 0:
        raise ValueError('Unexpected infrared pole')
    return float(total.uv), float(total.finite)
