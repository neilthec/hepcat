#!/usr/bin/env python3
"""Independent Feynman-gauge weak box check. Uses no HEPCAT library."""
import argparse
import csv
import ctypes as ct
from io import StringIO
from itertools import product
from math import pi, sqrt
from pathlib import Path
import numpy as np


# Component matrices of a two-spinor momentum. The integral library takes
# the corresponding Cartesian coefficients in the same order.
unit = np.eye(2, dtype=complex)
sigma = np.array([unit, [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
metric = np.array([1, -1, -1, -1])


def tensor_library(path, digits):
    library = ct.CDLL(str(path.resolve()))
    library.start.argtypes = []
    library.start.restype = ct.c_int
    precision = library.start()
    if precision != digits:
        raise ValueError(f"Expected {digits} significand bits for loop integrals, got {precision}")
    doubles = np.ctypeslib.ndpointer(float, flags="C_CONTIGUOUS")
    library.moments.argtypes = [doubles, doubles, doubles,
                               np.ctypeslib.ndpointer(complex, shape=(5, 5), flags="C_CONTIGUOUS")]
    library.moments.restype = ct.c_int

    def tensor(shifts, invariants, masses):
        result = np.empty((5, 5), complex)
        code = library.moments(np.array(shifts, float), np.array(invariants, float),
                               np.square(np.array(masses, float)), result)
        if code or not np.isfinite(result).all():
            raise ArithmeticError(f"COLLIER failure {code} at {invariants} with masses {masses}")
        return result
    return tensor


def external(E, mass, cosine):
    """Two columns per chirality, ordered by physical helicity (-,+)."""
    c, t = sqrt((1+cosine)/2), sqrt((1-cosine)/2)
    basis = np.array([[-t, c], [c, t]])
    big = sqrt(E+sqrt(E*E-mass*mass))
    small = mass/big
    fermion = (basis * [big, small], basis * [small, big])
    anti = (basis * [small, big], -basis * [big, small])
    return fermion, anti


def vertex(name, n, left_mass, right_mass, charge, isospin):
    """Act on a two-component pair in chirality order.

    Masses are ordered as bar(fermion), fermion at the vertex.
    The common factor -i is stripped off each rule.
    """
    if name == "h":
        a = b = right_mass/vev
    elif name == "chi":
        a = 2j * isospin * right_mass/vev
        b = -a
    elif name == "phi":
        # The weak partner has opposite isospin and is on the other side.
        a = -2*isospin * sqrt(2)*left_mass/vev
        b = 2*isospin * sqrt(2)*right_mass/vev
    else:
        if name == "A":
            a = b = e*charge
        elif name == "Z":
            a = e*(isospin-charge*sw**2)/(sw*cw)
            b = -e*charge*sw/cw
        elif name == "W":
            a, b = e/(sqrt(2)*sw), 0
        else:
            raise ValueError(name)
        return lambda L, R: (a*sigma[n] @ L, b*metric[n]*sigma[n] @ R)
    return lambda L, R: (b*R, a*L)


def paired(bar, spinor):
    return bar[0].T.conj() @ spinor[0] + bar[1].T.conj() @ spinor[1]


def line(bar, spinor, left, right, mass, shift, sign):
    """Numerator coefficients of the constant and four linear terms.

    The chirality-preserving part uses the two momentum matrices.
    The opposite chirality part uses the mass.
    """
    L, R = right(*spinor)
    q = np.einsum("i,ijk->jk", shift, sigma)
    qbar = np.einsum("i,ijk->jk", metric*shift, sigma)
    values = [paired(bar, left(qbar @ L + mass*R, q @ R + mass*L))]
    for norm, basis in zip(metric, sigma):
        values.append(paired(bar, left(sign*norm*basis @ L, sign*basis @ R)))
    return np.array(values)


def polarizations(boson):
    return enumerate(metric if boson in ("A", "Z", "W") else [-1])


def calculate(tensor, field, me, energy, z, rotate=False):
    mt, mb = inputs["Mtp"], inputs["Mb"]
    up = field == "t"
    m, partner, charge, t3 = (mt, mb, 2/3, .5) if up else (mb, mt, -1/3, -.5)
    E = energy/2
    p, k = sqrt(E*E-me*me), sqrt(E*E-m*m)
    beam, antibeam = external(E, me, 1)
    out, antiout = external(E, m, z)
    p1, p2 = np.array([E, 0., 0., p]), np.array([E, 0., 0., -p])
    spatial = np.array([0, k*sqrt(1-z*z), 0, k*z])

    # The tree includes separate Z and neutral Goldstone terms.
    born = np.zeros((2,)*4, complex)
    for name in ("A", "Z", "chi", "h"):
        for n, factor in polarizations(name):
            initial = vertex(name, n, me, me, -1, -.5)
            final = vertex(name, n, m, m, charge, t3)
            born += factor * np.einsum("ji,kl->ijkl", paired(antibeam, initial(*beam)),
                                      paired(out, final(*antiout))) / (energy**2-mass[name]**2)
    if np.max(np.abs(born.imag)) > 1e-14:
        raise ArithmeticError("Tree amplitude expected to be real at zero azimuth")

    def boxes(charged):
        top, bottom = (0., partner) if charged else (me, m)
        channels = ("W", "phi") if charged else ("Z", "chi", "h")
        result = np.zeros_like(born)
        for direct in ([not up] if charged else [True, False]):
            sign = 1 if direct else -1
            # r flows along the electron line. The second fermion carries
            # sign*(r+delta), with delta=p3-p1 or p4-p1.
            delta = sign*spatial - np.array([0., 0., 0., p])
            inv = [me*me, m*m, m*m, me*me, -delta @ delta, energy**2]
            shifts = [-p1, delta, p2]
            offset = np.zeros(4)
            if rotate:
                # Independent routing centered on the opposite fermion.
                shifts = [p2-delta, -delta, -p1-delta]
                inv = inv[2:4]+inv[:2]+inv[4:]
                offset = -delta
            cache = {}
            for A, B in product(channels, repeat=2):
                masses = (top, mass[A], bottom, mass[B])
                if rotate:
                    masses = masses[2:]+masses[:2]
                if masses not in cache:
                    cache[masses] = tensor(shifts, inv, masses)
                for (a, x), (b, y) in product(polarizations(A), polarizations(B)):
                    start = vertex(A, a, top, me, -1, .5 if charged else -.5)
                    end = vertex(B, b, me, top, -1, -.5)
                    initial = line(antibeam, beam, end, start, top, offset, 1)
                    near, far = ((A, a), (B, b)) if direct else ((B, b), (A, a))
                    left = vertex(*near, m, bottom, charge, t3)
                    right = vertex(*far, bottom, m, charge, -t3 if charged else t3)
                    final = line(out, antiout, left, right, bottom, sign*(delta+offset), sign)
                    result += x*y*np.einsum("aji,ab,bkl->ijkl", initial, cache[masses], final)
        return result/(16*pi*pi)

    return born.real, boxes(False), boxes(True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--double", action="store_true", help="Run a separate binary64 integral diagnostic")
    opts = parser.parse_args()
    tensor = tensor_library(opts.library, 53 if opts.double else 113)
    table = Path(__file__).resolve().parents[3]/"models"/"vars1.mdl"
    inputs = {k.strip(): float(v) for k, v, *_ in
              (line.split("|") for line in table.read_text().splitlines()[3:] if "|" in line)}
    e, sw, mw = inputs["EE"], inputs["SW"], inputs["MW"]
    cw = sqrt(1-sw*sw)
    mz, vev = mw/cw, 2*sw*mw/e
    mass = dict(A=0., Z=mz, chi=mz, h=inputs["Mh"], W=mw, phi=mw)
    points = [(400, -.64), (500, .3), (750, .79)]
    # Replace the saved comparison only after all kinematic points pass.
    with StringIO() as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("field,me,energy,cosine,h1,h2,h3,h4,born,neutral_re,neutral_im,charged_re,charged_im".split(","))
        for field, me, (energy, z) in product(("t", "b"), (inputs["Me"], 35.), points):
            B, N, C = calculate(tensor, field, me, energy, z)
            _, NR, CR = calculate(tensor, field, me, energy, z, rotate=True)
            for direct, rotated in ((N, NR), (C, CR)):
                np.testing.assert_allclose(direct, rotated, rtol=1e-9, atol=1e-16)
            for idx in np.ndindex(B.shape):
                signs = [2*i-1 for i in idx]
                writer.writerow([field, me, energy, z, *signs, B[idx], N[idx].real, N[idx].imag, C[idx].real, C[idx].imag])
            print(field, me, energy, z, "Born", .75*np.sum(B*B),
                  "neutral", 1.5*np.sum(B*N.real), "charged", 1.5*np.sum(B*C.real))
        opts.csv.write_text(out.getvalue())
