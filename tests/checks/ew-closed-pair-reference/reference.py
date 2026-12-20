#!/usr/bin/env python3
"""Closed fermion contributions to e E -> t T. Independent on-shell reference."""

import csv
from pathlib import Path

from mpmath import mp

# Use guard digits in the thresholds and in the real mass subtractions.
mp.dps = 50
real = mp.mpf
pi = mp.pi
half = real("0.5")

# Model 1, CKM = 1. All masses are in GeV, widths vanish, mu = MZ.
e, sw, mw = map(real, ("0.31333", "0.474", "80.385"))
cw = mp.sqrt(1 - sw**2)
v = 2 * mw * sw / e
w, z, h = mw**2, (mw/cw)**2, real(125)**2
mu2 = z


def doublets(electron):
    for up, down, colors in (("172.5", "4.2", 3), ("1.3", ".095", 3),
                             (".00216", ".00470", 3), ("0", electron, 1),
                             ("0", ".105", 1), ("0", "1.777", 1)):
        yield real(up)**2, real(down)**2, colors


def bubble(s, a):
    """Finite B0(s,a,a), upper rim. The second argument is a squared mass."""
    if not a:
        return 2 + mp.log(mu2/s) + 1j*pi
    r = 4*a/s
    if r > 1:
        b = mp.sqrt(r - 1)
        return 2 + mp.log(mu2/a) - 2*b*mp.atan(1/b)
    return 2 + mp.log(mu2/a) - mp.sqrt(1 - r)*(2*mp.acosh(1/mp.sqrt(r)) - 1j*pi)


def charged_mass(a, b, colors):
    """Real transverse W insertion at the pole, by direct parameter integration."""
    cuts = [real(0), real(1)]
    if mw > mp.sqrt(a) + mp.sqrt(b):
        center = (w + a - b)/(2*w)
        radius = mp.sqrt((w - a - b)**2 - 4*a*b)/(2*w)
        if a:
            cuts.append(center - radius)
        cuts.append(center + radius)

    def integrand(x):
        m2 = (1-x)*a + x*b
        t = w*x*(1-x)
        return (2*t - m2)*mp.log(mu2/abs(m2 - t)) if m2 != t else 0

    return colors*e**2/(16*pi**2*sw**2) * mp.quad(integrand, sorted(cuts))


def sample(electron, energy):
    s = real(energy)**2
    de = dw = dz = dh = dt = 0
    aa = az = zz = parallel = scalar = 0
    for up, down, colors in doublets(electron):
        dw += charged_mass(up, down, colors)
        for a, isospin in ((up, half), (down, -half)):
            q = isospin + (real(1)/6 if colors == 3 else -half)
            gv = (isospin/2 - q*sw**2)/(sw*cw)
            ga = isospin/(2*sw*cw)
            y = colors*a/(16*pi**2*v**2)
            log0 = mp.log(mu2/a) if a else 0

            def vector(p):
                b = bubble(p, a)
                return colors*e**2/(12*pi**2)*((p+2*a)*b - 2*a*log0 - p/3)

            def neutral(p):
                return (gv**2 + ga**2)*vector(p) - 2*y*z*bubble(p, a)

            dz += neutral(z).real
            zz += neutral(s)
            if not a:  # a massless, neutral neutrino
                continue
            de += colors*(e*q)**2*log0/(24*pi**2)
            aa += q**2*vector(s)
            az += q*gv*vector(s)
            tad = a*(1 + log0)
            dt += 4*v*y*tad
            dh -= 2*y*(2*tad + (4*a-h)*bubble(h, a).real)
            # Neutral Goldstone subtraction including the one-point term.
            chi = -2*y*(2*tad - s*bubble(s, a))
            parallel -= (chi + 4*y*tad)/s
            scalar -= 2*y*(2*tad + (4*a-s)*bubble(s, a))

    dc = (dw/w - dz/z)/2
    ds = -(cw/sw)**2*dc
    dv = dw/(2*w) + ds - de
    factors = (2*de - aa/s, -az/s - 2*sw*ds/cw,
               2*(de - ds - dc) - (zz - dz)/(s-z),
               parallel - 2*dv, -(scalar - dh)/(s-h) - 2*dv)
    for f in factors:
        yield f.real
        yield f.imag
    yield from (de, ds, dc, dv, dw, dz, dh, dt)


def main():
    names = ("photon", "mixing", "weak", "longitudinal", "scalar")
    parts = [name + suffix for name in names for suffix in ("_re", "_im")]
    with Path(__file__).with_name("reference.csv").open("w", newline="") as out:
        table = csv.writer(out, lineterminator="\n")
        table.writerow(["inputs", "sqrt_s", *parts, "de", "ds", "dc", "dv",
                        "dw", "dz", "dh", "tadpole"])
        for name, electron in (("model1", ".0005"), ("heavy", "35")):
            for energy in (400, 500, 750):
                values = [mp.nstr(a, 36) for a in sample(electron, energy)]
                table.writerow([name, energy, *values])


if __name__ == "__main__":
    main()
