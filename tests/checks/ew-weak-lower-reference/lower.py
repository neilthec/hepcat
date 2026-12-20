#!/usr/bin/env python3
"""Independent unitary-gauge check of weak two-line terms with canceled lines."""
import argparse
import csv
import ctypes as ct
from io import StringIO
from itertools import product
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np

# Only the separate Feynman check supplies the Pauli matrices, spinors and
# elementary Feynman rules. No HEPCAT source or generated amplitude is used.
other = Path(__file__).resolve().parents[1] / "ew-weak-box-reference"
sys.dont_write_bytecode = True
sys.path.insert(0, str(other))
import reference as ref


def tensors(path, scale2):
    lib = ct.CDLL(str(path.resolve()))
    lib.start.argtypes = [ct.c_double]
    lib.start.restype = ct.c_int
    if lib.start(scale2) != 113:
        raise RuntimeError("Use the 113-bit COLLIER build")
    doubles = np.ctypeslib.ndpointer(float, flags="C_CONTIGUOUS")
    lib.moments.argtypes = [ct.c_int, doubles, doubles, doubles,
                            np.ctypeslib.ndpointer(complex, shape=(2, 5, 5), flags="C_CONTIGUOUS")]
    lib.moments.restype = ct.c_int

    def tensor(shifts, invariants, masses):
        n = len(masses)
        if np.shape(shifts) != (n-1, 4) or len(invariants) != n*(n-1)//2:
            raise ValueError("Invalid Cartesian tensor request")
        out = np.empty((2, 5, 5), complex)
        code = lib.moments(n, np.array(shifts, float), np.array(invariants, float),
                           np.square(np.array(masses, float)), out)
        if code or not np.isfinite(out).all():
            raise ArithmeticError(f"COLLIER failure {code} at {invariants}, masses {masses}")
        # Check the metric in the full Cartesian UV arrays. For the finite
        # bubble and triangle, the external-space trace differs from its
        # D-dimensional trace by twice the UV part of the metric coefficient.
        uv, finite = out
        expected = np.zeros_like(uv)
        metric = np.diag(ref.metric)
        if n == 2:
            a, b = (x*x for x in masses)
            c = (a+b)/4 - invariants[0]/12
            q = shifts[0]
            expected[0, 0] = 1.
            expected[1:, 0] = expected[0, 1:] = -q/2
            expected[1:, 1:] = c*metric + np.outer(q, q)/3
            trace = ref.metric @ finite[1:, 1:].diagonal()
            tadpole = b*(1 + np.log(scale2/b)) if b else 0.
            np.testing.assert_allclose(trace, tadpole + a*finite[0, 0] + 2*c, rtol=2.e-13)
        if n == 3:
            expected[1:, 1:] = metric/4
            shift = shifts[1] - shifts[0]
            bubble = tensor([shift], [invariants[1]], masses[1:])[1, 0, 0]
            trace = ref.metric @ finite[1:, 1:].diagonal()
            np.testing.assert_allclose(trace, bubble + masses[0]**2*finite[0, 0] + .5, rtol=2.e-13)
        np.testing.assert_allclose(uv, expected, rtol=2.e-13, atol=1.e-20)
        return out
    return tensor


def polarizations(boson):
    if boson == "h":
        return [(0, -1.)]
    return [*enumerate(ref.metric), ("q", -1./mass[boson]**2)]


def endpoint(boson, spinors, offset, sign, m_ext, *couplings):
    """Apply an endpoint with constant polarization or momentum offset+sign*f.

    For the left endpoint we take the adjoint after applying the rule. Each
    elementary Z, W or physical Higgs action here is Hermitian.
    """
    name, index = boson
    coeff = np.zeros((5, 2, 2, 2), complex)
    if index == "q":
        for j in range(4):
            component = np.array(ref.vertex(name, j, *couplings)(*spinors))
            coeff[0] += offset[j]*component
            coeff[1+j] = sign*component
        # The offset is the positive-energy momentum of this external spinor.
        # Its contraction interchanges L and R, with +m for the fermion
        # (sign -1), -m for the antifermion (sign +1). Avoid subtracting
        # E and |p| when recovering contributions of order m_e squared.
        stable = -sign*m_ext*np.array(ref.vertex(name, 0, *couplings)(*spinors[::-1]))
        norm = offset[0]*np.max(abs(coeff[1:]))
        np.testing.assert_allclose(coeff[0], stable, atol=1.e-13*norm, rtol=0.)
        coeff[0] = stable
    else:
        coeff[0] = ref.vertex(name, index, *couplings)(*spinors)
    return coeff


def divide(left, right, m):
    """Divide the unreduced polynomial in fermion momentum f by f^2-m^2."""
    # Basis on each of the three factors: 1, f0, f1, f2, f3.
    # Keep the two external spin indices for each helicity pair.
    L, R = right[:, 0], right[:, 1]
    internal = np.empty((5, *right.shape), complex)
    internal[0, :, 0] = m*R
    internal[0, :, 1] = m*L
    for j, (g, s) in enumerate(zip(ref.metric, ref.sigma), 1):
        internal[j, :, 0] = g*s @ L
        internal[j, :, 1] = s @ R
    poly = np.einsum("acsi,bkcsj->abkij", left.conj(), internal)
    # A longitudinal endpoint produces an inverse fermion factor. With two
    # such endpoints the quotient can be linear. Read the f0^2 and fj^3
    # coefficients, then restore the constant and linear parts of the remainder.
    Q = np.empty((5, 2, 2), complex)
    Q[0] = poly[1, 1, 0] + poly[1, 0, 1] + poly[0, 1, 1]
    H = np.empty_like(Q)
    H[0] = poly[0, 0, 0] + m*m*Q[0]
    for j, g in enumerate(ref.metric, 1):
        Q[j] = g*poly[j, j, j]
        H[j] = poly[j, 0, 0] + poly[0, j, 0] + poly[0, 0, j] + m*m*Q[j]

    # Check every monomial, including the mixed products excluded from Q.
    # Symmetrize the degree-three tensor of homogeneous coordinates.
    difference = poly.copy()
    difference[:, 0, 0] += m*m*Q - H
    for j, g in enumerate(ref.metric, 1):
        difference[:, j, j] -= g*Q
    sym = (difference + difference.transpose(1, 2, 0, 3, 4)
           + difference.transpose(2, 0, 1, 3, 4))
    sym += sym.swapaxes(0, 1).copy()
    powers = np.sum(np.indices((5, 5, 5)) > 0, axis=0)
    for n in range(4):
        deg = powers == n
        norm = np.max(np.abs(poly[deg]))
        if n < 2:
            norm = max(norm, np.max(abs(m*m*(Q[0] if n == 0 else Q[1:]))))
        if np.max(np.abs(sym[deg])) > 1.e-12*norm:
            raise ArithmeticError(f"Failed polynomial division at degree {n}")
    return H, Q


def shifted(line, shift, sign):
    """Put the two polynomials in the common integration variable."""
    result = np.array(line)
    result[:, 0] += np.einsum("j,ajkl->akl", shift, result[:, 1:])
    result[:, 1:] *= sign
    return result


def calculate(tensor, sector, field, me, energy, z, reverse):
    charged = sector == "charged"
    mt, mb = inputs["Mtp"], inputs["Mb"]
    up = field == "t"
    m, partner, charge, t3 = (mt, mb, 2/3, .5) if up else (mb, mt, -1/3, -.5)
    mi, mf = (0., partner) if charged else (me, m)
    E = energy/2
    beam, antibeam = ref.external(E, me, 1)
    out, antiout = ref.external(E, m, z)
    P = np.array([energy, 0., 0., 0.])
    p1 = np.array([E, 0., 0., sqrt(E*E-me*me)])
    p2 = P-p1
    p = sqrt(E*E-m*m)
    p3 = np.array([E, p*sqrt(1-z*z), 0., p*z])
    p4 = P-p3
    s, a, b = energy**2, me**2, m**2
    channels = ("W",) if charged else ("Z", "h")
    result = np.zeros((4, 2, 2, 2, 2, 2), complex)
    for direct in ([not up] if charged else [True, False]):
        # k descends from the incident electron vertex. If reverse is set
        # take the other boson's momentum P-k as integration variable instead.
        target = p3 if direct else p4
        sign = 1 if direct else -1
        r, l, flow = (p1, target, -1) if not reverse else (-p2, target-P, 1)
        delta = r-l
        t = -delta @ delta
        for A, B in product(channels, repeat=2):
            ma, mbos = (mass[B], mass[A]) if reverse else (mass[A], mass[B])
            ri, lf = flow*r, flow*l
            B2 = tensor([-P], [s], [ma, mbos])
            C3f = tensor([-P, lf], [s, b, b], [ma, mbos, mf])
            C3i = tensor([-P, ri], [s, a, a], [ma, mbos, mi])
            D4 = tensor([ri, -P, lf], [a, a, b, b, s, t], [ma, mi, mbos, mf])
            for (i, x), (j, y) in product(polarizations(A), polarizations(B)):
                # At each vertex contract the longitudinal component with
                # the FULL momentum k or P-k, including the loop variable.
                start = endpoint((A, i), beam, p1, -1, me, mi, me, -1, .5 if charged else -.5)
                end = endpoint((B, j), antibeam, p2, 1, me, me, mi, -1, -.5)
                near, far = ((A, i), (B, j)) if direct else ((B, j), (A, i))
                left = endpoint(near, out, p3, -1, m, m, mf, charge, t3)
                right = endpoint(far, antiout, p4, 1, m, mf, m, charge, -t3 if charged else t3)
                hi, qi = shifted(divide(end, start, mi), r, flow)
                hf, qf = shifted(divide(left, right, mf), sign*l, sign*flow)
                for accum, (top, moments, bottom) in zip(result, [
                        (qi, C3f, hf), (hi, C3i, qf), (qi, B2, qf), (hi, D4, hf)]):
                    accum += x*y*np.einsum("aji,vab,bkl->vijkl", top, moments, bottom)
    return result/(16*pi*pi)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("csv", type=Path)
    opts = parser.parse_args()
    table = Path(__file__).resolve().parents[3]/"models"/"vars1.mdl"
    inputs = {k.strip(): float(v) for k, v, *_ in
              (line.split("|") for line in table.read_text().splitlines()[3:] if "|" in line)}
    ref.e, ref.sw, mw = inputs["EE"], inputs["SW"], inputs["MW"]
    ref.cw = sqrt(1-ref.sw**2)
    mz, ref.vev = mw/ref.cw, 2*ref.sw*mw/ref.e
    mass = dict(Z=mz, h=inputs["Mh"], W=mw)
    tensor = tensors(opts.library, mz*mz)
    with (other/"reference.csv").open() as stream:
        boxes = {tuple(row[k] if k=="field" else float(row[k]) for k in
                       ("field", "me", "energy", "cosine", "h1", "h2", "h3", "h4")): row
                 for row in csv.DictReader(stream)}
    points = [(400, -.64), (500, .3), (750, .79)]
    keys = ["sector", "field", "me", "energy", "cosine", "h1", "h2", "h3", "h4"]
    components = [part+"_"+c for part in ("upper", "lower", "both") for c in ("uv", "re", "im")]
    with StringIO() as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(keys + components)
        for sector, field, me, (energy, z) in product(("neutral", "charged"), ("t", "b"),
                                                      (inputs["Me"], 35.), points):
            args = tensor, sector, field, me, energy, z
            data = calculate(*args, False)
            routed = calculate(*args, True)
            np.testing.assert_allclose(data, routed, rtol=1.e-11, atol=1.e-17)
            np.testing.assert_allclose(data[:, 0].imag, 0., atol=1.e-16)
            np.testing.assert_allclose(data[3, 0], 0., atol=1.e-16)
            for idx in np.ndindex((2,)*4):
                key = field, me, energy, z, *(2*i-1 for i in idx)
                old = boxes[key]
                box = complex(float(old[sector+"_re"]), float(old[sector+"_im"]))
                np.testing.assert_allclose(data[(3, 1, *idx)], box, rtol=1.e-11, atol=1.e-17)
                row = [sector, *key]
                for part in data[:3]:
                    uv, finite = part[(slice(None), *idx)]
                    row.extend([uv.real, finite.real, finite.imag])
                writer.writerow(row)
            print(sector, field, me, energy, z, "max routing change", np.max(abs(data-routed)))
        opts.csv.write_text(out.getvalue())
