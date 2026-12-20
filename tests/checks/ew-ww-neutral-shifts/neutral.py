#!/usr/bin/env python3
"""Feynman check of neutral s-channel insertions and shifts in e E -> W- W+."""
import argparse
import csv
from functools import lru_cache
from itertools import product
from math import sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "ew-pair-weak-reference"))
import shifts as ew
sys.path.insert(0, str(here.parent / "ew-ww-reference"))
from reference import WW, adj, dot, helicities, metric, sigma, spinors

mp = ew.mp
mp.mp.dps = 55
u = ew.unitary


def photon(m):
    """Reconstruct both the mass and the residue shift from an open e,A loop."""
    a = m*m
    B = u.bubble(a, a, 0)
    Q = B.value-u.A(a)/(2*a)
    dQ = (B.value-2*Q)/(2*a)+B.slope
    vector = 2*Q-ew.dim(Q)
    slope = 2*dQ-ew.dim(dQ)+ew.dim(B.slope)
    dm = -u.prefactor*(vector+ew.dim(B.value))
    residue = u.prefactor*(vector+2*a*slope)
    log = mp.log(u.mu2/a)
    for value, expected in ((dm, ew.Terms(3, 0, 4+3*log)), (residue, ew.Terms(1, 2, 4+3*log))):
        residual = value + u.prefactor*expected
        if max(abs(x) for x in (residual.uv, residual.ir, residual.finite)) > mp.mpf("1e-35"):
            raise ArithmeticError("Incorrect photonic mass or residue shift")
    return dm*m, residue


@lru_cache(None)
def corrections(beam):
    t = u.counterterms()
    dm, dL, dR = ew.external(beam, "U")
    mass, residue = photon(ew.fermions[beam][0])
    return dict(w=t["dM2_W"], z=t["dM2_Z"], h=t["dM2_H"], e=t["de_over_e"],
                W=t["dZ_WW"]), dict(m=dm+mass, L=dL+residue, R=dR+residue)


@lru_cache(None)
def coefficients(beam, energy):
    """Differentiate the complete neutral exchange with fixed external spinors."""
    s = mp.mpf(energy)**2
    mass = ew.fermions[beam][0]
    parameters, lepton = corrections(beam)
    parameters = dict(parameters, **{i: u.sigma(i, s) for i in ("AA", "AZ", "ZZ", "HH")})

    def exchange(change):
        # Perturb the bare masses and electric charge together. Recompute
        # the angle, scalar coupling and both W end factors in that theory.
        w = ew.w+change("w")
        z = ew.z+change("z")
        h = ew.h+change("h")
        e = ew.e*(1+change("e"))
        m = mass+change("m")
        cw, sw = mp.sqrt(w/z), mp.sqrt(1-w/z)
        g = e/sw
        W = mp.sqrt(1+change("W"))
        L, R = mp.sqrt(1+change("L")), mp.sqrt(1+change("R"))
        # The two-point insertion on a neutral line is equivalently
        # obtained by perturbing the full 2x2 inverse before inversion.
        inverse = mp.matrix([[s+change("AA"), change("AZ")],
                             [change("AZ"), s-z+change("ZZ")]])
        out = mp.lu_solve(inverse, mp.matrix([e, g*cw])*W**2)
        incident = mp.matrix([[-e, g/cw*(sw**2-mp.mpf(".5"))], [-e, g/cw*sw**2]])
        left, right = incident*out
        scalar = (m*g/(2*mp.sqrt(w)))*(g*mp.sqrt(w))/(s-h+change("HH"))
        return mp.matrix([L**2*left, R**2*right, L*R*W**2*scalar])

    def slope(changes, part):
        def sample(t):
            return exchange(lambda name: t*getattr(changes.get(name, ew.Terms()), part))

        def central(t):
            return (sample(t)-sample(-t))/(2*t)

        result = central(mp.mpf("1e-18"))
        check = central(mp.mpf("1e-15"))
        if mp.norm(check-result) > mp.mpf("1e-24")*mp.norm(result):
            raise ArithmeticError("Counterterm derivative did not converge")
        return result

    born = exchange(lambda name: 0)
    data = [born]
    for shifts in (parameters, lepton):
        uv, finite, ir = [slope(shifts, part) for part in ("uv", "finite", "ir")]
        if mp.norm(ir+2*u.prefactor*born) > mp.mpf("1e-28")*mp.norm(born):
            raise ArithmeticError("Incorrect external soft pole")
        data.extend([uv, finite, ir])
    return np.array([list(row) for row in data], complex)


def amplitudes(beam, energy, cosine):
    E = energy/2
    m = float(ew.fermions[beam][0])
    k = sqrt(E*E-float(ew.w))
    q = np.array([E, k*sqrt(1-cosine*cosine), 0., k*cosine])
    r = metric*q
    coef = coefficients(beam, energy)
    for a, b, c, d in helicities:
        x, y = WW(E, k, cosine, c, d)
        u1, v2 = spinors(E, m, a, b)
        J = dot(x, y)*(q-r)+2*dot(x, r)*y-2*dot(y, q)*x
        if abs(J[0]) > 1.e-11:
            raise ArithmeticError("The elementary W pair must be transverse")
        contractions = [(v2[0] @ sigma @ u1[0]) @ J, (v2[1] @ adj @ u1[1]) @ J,
                        dot(x, y)*(v2[0] @ u1[1]+v2[1] @ u1[0])]
        result = coef @ contractions
        if not np.isfinite(result).all() or np.max(np.abs(result[[0, 1, 3, 4, 6]].imag)) > 1.e-14:
            raise ArithmeticError("Invalid Born or pole")
        row = [beam, energy, cosine, a, b, c, d, result[0].real]
        for uv, val, ir in result[1:].reshape(2, 3):
            row.extend([uv.real, val.real, val.imag, ir.real])
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    parts = product(("bosonic", "external"), ("uv", "re", "im", "ir"))
    keys = ["beam", "energy", "cosine", "h1", "h2", "h3", "h4", "born"]
    rows = []
    for point in product(("e", "x"), (400, 500, 750), (-.64, .3, .79)):
        rows.extend(amplitudes(*point))
    with args.output.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(keys+["_".join(fields) for fields in parts])
        writer.writerows(rows)
    print(f"{len(rows)} signed s-channel comparisons prepared")
