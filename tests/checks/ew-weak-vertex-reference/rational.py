#!/usr/bin/env python3
"""Finite shift of the massive vertex under D-dimensional angular contractions."""
import argparse
import csv
from io import StringIO
from itertools import product
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
import vertex as v


def uv(h):
    """Metric contraction of the rank-two UV triangle in external space."""
    return np.einsum("i,iiabcd->abcd", v.ref.metric, h[1:, 1:])/4


def shift(a, b, p, q):
    """Continue the surviving mass and momentum on the two bubble terms."""
    # After dL cancels the surviving momentum is q-k. Setting k=q
    # isolates the mass term. Its first moment at the UV pole uses k=q/2.
    # Interchange p and q for the second denominator cancellation.
    mass = vector = 0.
    for polynomial, momentum in ((a, q), (b, p)):
        x = np.einsum("i,iabcd->abcd", momentum, polynomial[1:])
        mass += polynomial[0]+x
        vector -= x/2
    value = -mass/2-vector
    np.testing.assert_allclose(value, -(a[0]+b[0])/2, rtol=2.e-12, atol=1.e-16)
    return value


def calculate(leg, sector, field, me, energy, z):
    species = dict(t=(inputs["Mtp"], 2/3, .5), b=(inputs["Mb"], -1/3, -.5),
                   m=(inputs["Mm"], -1, -.5), e=(me, -1., -.5), nu=(0., 0., .5))
    pair = ["e", field]
    charged = sector == "charged"
    outer = pair[leg]
    partner = dict(e="nu", m="nu", t="b", b="t")[outer] if charged else outer
    ext, internal = species[outer], species[partner]
    spectator = species[pair[1-leg]]
    left, right = v.line(leg, ext, energy, z if leg else 1)
    p, q = left[1], right[1]
    other = v.line(1-leg, spectator, energy, 1 if leg else z)
    terms = list(v.exchange(internal, spectator, other, energy**2, 1-leg))
    # v.exchange lists the two vector exchanges, then h and chi.
    if len(terms) != 10:
        raise ValueError("Expected eight vector and two scalar components")
    result = np.zeros((2,)*4, complex)
    modes = ("W", "phi") if charged else ("Z", "chi", "h")
    for name in modes:
        dual = name in ("W", "Z")
        # At a charged scalar end change the isospin to that of the
        # internal partner. Its charge is immaterial to the scalar rule.
        source = (ext[0], ext[1], internal[2]) if name == "phi" else ext
        for n, weight in v.ref.polarizations(name):
            l, _ = v.endpoint(name, n, source, internal, left)
            r, _ = v.endpoint(name, n, source, internal, right)
            hv, dv = v.contracted(l, r, terms[:8])
            hs, ds = v.contracted(l, r, terms[8:])
            a, b = v.divide_center(dv+ds, p, q, ext[0], internal[0])
            # Each trace factor is linear in D. Recover the coefficient
            # of epsilon by differencing at D=3 and 5. The two endpoint
            # contractions together give at most a quadratic polynomial.
            def residue(D):
                vector, scalar = (D-2)/2, D/4
                return vector**(1+dual)*uv(hv)+scalar**(1+dual)*uv(hs)

            by_division = residue(3)-residue(5)
            if dual:
                by_division += shift(a, b, p, q)

            # Independent check. Use the full central Z in the triangle,
            # without dividing, and extract the coefficient of k_i squared
            # by central differences of the original Feynman vertex.
            def full(k):
                x = v.raw_ends(k, name, n, source, internal, left)
                y = v.raw_ends(k, name, n, source, internal, right)
                return sum(v.contracted(x, y, terms[:8]))+sum(v.contracted(x, y, terms[8:]))/2

            zero = full(np.zeros(4))
            raw = sum(g*(full(k)+full(-k)-2*zero)
                      for g, k in zip(v.ref.metric, energy*np.eye(4)))/(8*energy**2)
            projected = uv(hv)+uv(hs)/2
            norm = max(np.max(abs(projected)), np.max(abs(raw)))
            np.testing.assert_allclose(raw-projected, (a[0]+b[0])/2,
                                       atol=5.e-13*norm, rtol=1.e-12)
            direct = -projected-dual*raw
            np.testing.assert_allclose(direct, by_division, atol=5.e-13*norm, rtol=1.e-12)
            result += weight*by_division
    result = result.transpose(1, 0, 2, 3) if leg == 0 else result.transpose(3, 2, 0, 1)
    return result/(16*pi*pi)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    opts = parser.parse_args()
    paths = Path(__file__).resolve().parents[3]
    inputs = {k.strip(): float(x) for k, x, *_ in
              (line.split("|") for line in (paths/"models"/"vars1.mdl").read_text().splitlines()[3:]
               if "|" in line)}
    v.ref.e, v.ref.sw, mw = inputs["EE"], inputs["SW"], inputs["MW"]
    v.ref.cw = sqrt(1-v.ref.sw**2)
    mz, v.ref.vev = mw/v.ref.cw, 2*v.ref.sw*mw/v.ref.e
    v.mass = dict(A=0., Z=mz, h=inputs["Mh"], W=mw, chi=mz, phi=mw)
    points = [(400, -.64), (500, .3), (750, .79)]
    keys = ["sector", "field", "me", "energy", "cosine", "h1", "h2", "h3", "h4"]
    with StringIO() as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(keys + ["incident_shift", "outgoing_shift"])
        for sector, field, me, (energy, z) in product(("neutral", "charged"), ("t", "b", "m"),
                                                      (inputs["Me"], 35.), points):
            data = np.array([calculate(i, sector, field, me, energy, z) for i in range(2)])
            np.testing.assert_allclose(data.imag, 0., atol=1.e-17)
            for idx in np.ndindex((2,)*4):
                row = [sector, field, me, energy, z, *(2*i-1 for i in idx)]
                writer.writerow(row + list(data.real[(slice(None), *idx)]))
        opts.csv.write_text(out.getvalue())
