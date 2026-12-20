#!/usr/bin/env python3
"""Independent two-component Feynman calculation of the two-boson vertices."""
import argparse
import csv
import ctypes as ct
from io import StringIO
from itertools import islice, product
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent/"ew-weak-vertex-reference"))
import vertex as v

ref = v.ref
g = ref.metric
G = np.diag(g)
# Monomial exponents of the six factors. Letter 0 is the constant 1.
letters = np.indices((4,)*6)
powers = tuple((letters == n).sum(axis=0) for n in (1, 2, 3))


def tensors(path, scale2):
    lib = ct.CDLL(str(path.resolve()))
    lib.start.argtypes = [ct.c_double]
    lib.start.restype = ct.c_int
    if lib.start(scale2) != 113:
        raise RuntimeError("Use 113-bit COLLIER")
    doubles = np.ctypeslib.ndpointer(float, flags="C_CONTIGUOUS")
    lib.moments.argtypes = [doubles, doubles, doubles,
                            np.ctypeslib.ndpointer(complex, shape=(2, 7, 7, 7), flags="C_CONTIGUOUS")]
    lib.moments.restype = ct.c_int

    def tensor(shifts, inv, masses):
        m = np.empty((2, 7, 7, 7), complex)
        code = lib.moments(np.array(shifts, float), np.array(inv, float),
                           np.square(np.array(masses, float)), m)
        if code or not np.isfinite(m).all():
            raise ArithmeticError(f"COLLIER failure {code} at {inv}, masses {masses}")
        np.testing.assert_allclose(m[0, 2, 0, 0], .25, rtol=1.e-14)
        np.testing.assert_allclose(m[0, 0, 2, 0], -.25, rtol=1.e-14)
        np.testing.assert_allclose(m[0, 0, 0, 2], -.25, rtol=1.e-14)
        return m
    return tensor


def axes(z, rotate):
    # From the pair rest-frame longitudinal and two transverse axes
    # back to the common scattering coordinates used by the spinors.
    t = sqrt(1-z*z)
    basis = np.array([[1., 0., 0., 0.], [0., t, 0., z],
                      [0., z, 0., -t], [0., 0., 1., 0.]])
    if rotate:
        basis[2:] = np.array([[.6, .8], [-.8, .6]]) @ basis[2:]
    return basis


def open_line(X, Y, ext, f, states, basis):
    """The two end indices, external spins, and the affine loop momentum."""
    m, charge, t = ext
    raw = np.zeros((5, 4, 4, 2, 2), complex)
    for i, j in product(range(1 if X == "h" else 4), range(1 if Y == "h" else 4)):
        a = ref.vertex(X, i, m, f, charge, t)
        b = ref.vertex(Y, j, f, m, charge, t)
        raw[:, i, j] = ref.line(states[0][0], states[1][0], a, b, f, np.zeros(4), 1)
    rotation = np.zeros((5, 5))
    rotation[0, 0] = 1
    rotation[1:, 1:] = basis
    return np.einsum("pi,qj,rk,ijkab->pqrab", rotation, basis, basis, raw, optimize=True)


def spectator(leg, species, energy, z, basis, full):
    """Neutral exchanges between the trilinear coupling and the other line."""
    shell = v.line(1-leg, species, energy, 1 if leg else z)
    # Four photon components, four Z components, one physical scalar.
    currents = v.exchange(species, species, shell, energy**2, 1-leg)
    beam = np.zeros((3, 4, 2, 2), complex)
    for i, (_, w, longitudinal) in enumerate(islice(currents, 9)):
        beam[i//4, i%4] = w*(1+longitudinal if full else 1)
    return np.einsum("ij,xjab->xiab", basis, beam)


def projector(name, x, full):
    # First two axes are the two polynomial letters.
    P = np.zeros((4, 4, 4, 4))
    if name == "h":
        P[0, 0, 0, 0] = 1.
    else:
        P[0, 0] = G
        if full:
            P -= np.einsum("ai,bj->abij", x, x)/v.mass[name]**2
    return P


def trilinear(X, Y, x, y, z, t3):
    """All momenta outgoing. The last index is the external polarization."""
    H, Z = v.mass["h"], v.mass["Z"]
    T = np.zeros((4, 4, 4, 4))
    trace = np.zeros_like(T)
    if X == Y:
        if X == "h":
            T[0, 0, 0, 0] = -3*H*H/ref.vev
            yield 2, T, trace
        else:
            T[0, :, :, 0] = 2*v.mass[X]**2/ref.vev*G
            yield 2, T, T
    else:
        if X == "h":
            T[0, 0] = -2*Z*Z/ref.vev*G
        else:
            T[0, :, 0, :] = -2*Z*Z/ref.vev*G
        yield 1, T, trace
    if X == "W":
        # Attach the exchanged neutral vector in all three positions.
        trace = np.einsum("ij,ak->aijk", G, (x-y)*g)
        triple = (trace + np.einsum("jk,ai->aijk", G, (y-z)*g)
                  + np.einsum("ki,aj->aijk", G, (z-x)*g))
        for index, coupling in enumerate((ref.e, ref.e*ref.cw/ref.sw)):
            yield index, 2*t3*coupling*triple, 2*t3*coupling*trace


def evaluate(X, Y, loop, currents, p, q, t3, moments, full, offset):
    # Write each factor in the homogeneous basis 1,k0,kz,kx or 1,k0,kz,ky.
    output = np.zeros((2, 2, 2, 2, 2), complex)
    for axis in (2, 3):
        k = np.eye(4)[[0, 0, 1, axis]]
        k[0] = 0.
        x, y = -k, k.copy()
        x[0], y[0] = p-offset, offset-q
        z = -(x+y)
        lx = projector(X, x, full)
        ry = projector(Y, y, full)
        L = loop[[0, 1, 2, axis+1]]
        L[0] += offset[0]*loop[1] + offset[1]*loop[2]
        # Average over an internal direction parallel or perpendicular
        # to a transverse spectator component. The radial moment is
        # obtained from the single-axis tensor by restoring its trace.
        samples = moments[(slice(None), *powers)]
        n = powers[-1]//2
        radial = np.array([1., 2., 8/3, 16/5])[n]
        radial_1 = -radial*np.array([0., 1., 3/2, 11/6])[n]
        angular_1 = np.zeros(4)
        angular_1[axis] = .5
        angular_1[5-axis] = -.5
        ordinary = samples*radial/2
        continued = samples[0, ..., None]*(radial_1[..., None]/2+
                                          radial[..., None]*angular_1)
        for index, T, trace in trilinear(X, Y, x, y, z, t3):
            # Form the raw numerator before integration. Six factors:
            # fermion, the two vector products (two letters each), center.
            raw = np.einsum("aijuv,bcim,dejn,fmnh->abcdefhuv", L, lx, ry, T, optimize=True)
            value = np.tensordot(ordinary, raw, axes=(range(1, 7), range(6)))
            if full:
                value[1] += np.einsum("abcdefh,abcdefhuv->huv", continued, raw)
                if np.any(trace):
                    # The directly contracted pair of indices in the two
                    # metric terms gives D on a mass and 2-D on momentum.
                    change = -L
                    change[0] += .5*loop[0]
                    metric = np.einsum("aijuv,im,jn,fmnh->afhuv", change, G, G, trace)
                    value[1] += np.einsum("af,afhuv->huv", ordinary[0, :, 0, 0, 0, 0, :], metric)
            output += np.einsum("nhab,hij->nabij", value, currents[index])
    return output


def calculate(leg, field, me, energy, z, sector, rotate=False):
    species = dict(t=(inputs["Mtp"], 2/3, .5), b=(inputs["Mb"], -1/3, -.5),
                   m=(inputs["Mm"], -1, -.5), e=(me, -1., -.5), nu=(0., 0., .5))
    pair = ["e", field]
    charged = sector == "charged"
    outer = pair[leg]
    partner = dict(e="nu", m="nu", t="b", b="t")[outer] if charged else outer
    ext, other = species[outer], species[pair[1-leg]]
    m, f = ext[0], species[partner][0]
    c = z if leg else 1
    basis = axes(c, rotate)
    states = v.line(leg, ext, energy, c)
    p, q = (np.array([momentum[0], sqrt(energy**2/4-m*m), 0., 0.]) for _, momentum in states)
    total = np.zeros((2,)*6, complex)
    beams = [spectator(leg, other, energy, z, basis, full) for full in (False, True)]
    for X, Y in ([("W", "W")] if charged else product(("h", "Z"), repeat=2)):
        loop = open_line(X, Y, ext, f, states, basis)
        if rotate:
            # Route through the left boson, keeping the full numerator.
            offset = p
            moments = tensor([p-q, p], [energy**2, m*m, m*m], [v.mass[X], v.mass[Y], f])
        else:
            offset = np.zeros(4)
            moments = tensor([-p, -q], [m*m, energy**2, m*m], [f, v.mass[X], v.mass[Y]])
        for full in (False, True):
            total[int(full)] += evaluate(X, Y, loop, beams[full], p, q, ext[2], moments, full, offset)
    order = (0, 1, 3, 2, 4, 5) if leg == 0 else (0, 1, 5, 4, 2, 3)
    return total.transpose(order)/(16*pi*pi)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("csv", type=Path)
    options = parser.parse_args()
    table = here.parents[2]/"models"/"vars1.mdl"
    inputs = {k.strip(): float(x) for k, x, *_ in
              (line.split("|") for line in table.read_text().splitlines()[3:] if "|" in line)}
    ref.e, ref.sw, mw = inputs["EE"], inputs["SW"], inputs["MW"]
    ref.cw = sqrt(1-ref.sw**2)
    mz, ref.vev = mw/ref.cw, 2*ref.sw*mw/ref.e
    v.mass = dict(A=0., Z=mz, h=inputs["Mh"], W=mw, chi=mz, phi=mw)
    tensor = tensors(options.library, mz*mz)
    points = [(400, -.64), (500, .3), (750, .79)]
    keys = ["sector", "field", "me", "energy", "cosine", "h1", "h2", "h3", "h4"]
    components = [leg+"_"+part+"_"+c for leg in ("incident", "outgoing")
                  for part in ("dual", "continued") for c in ("uv", "re", "im")]
    with StringIO() as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(keys + components)
        worst = 0.
        for sector, field, me, (energy, z) in product(("neutral", "charged"), ("t", "b", "m"),
                                                      (inputs["Me"], 35.), points):
            data = np.array([calculate(i, field, me, energy, z, sector) for i in range(2)])
            np.testing.assert_allclose(data[:, :, 0].imag, 0., atol=1.e-15)
            rotated = np.array([calculate(i, field, me, energy, z, sector, True) for i in range(2)])
            np.testing.assert_allclose(data, rotated, atol=2.e-15, rtol=1.e-10)
            worst = max(worst, np.max(np.abs(data-rotated)))
            for idx in np.ndindex((2,)*4):
                row = [sector, field, me, energy, z, *(2*i-1 for i in idx)]
                for leg, part in product(range(2), repeat=2):
                    uv, finite = data[(leg, part, slice(None), *idx)]
                    row.extend([uv.real, finite.real, finite.imag])
                writer.writerow(row)
        options.csv.write_text(out.getvalue())
        print(f"Maximum absolute change under rerouting and rotation {worst:.3g}")
