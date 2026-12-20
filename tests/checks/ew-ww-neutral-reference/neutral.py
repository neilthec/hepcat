#!/usr/bin/env python3
"""Independent Feynman check of the incident neutral vertex in W pair production."""
import argparse
import csv
from itertools import product
from math import acosh, pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "ew-ww-current-reference"))
import current as ww

# The pair and W benchmarks both use a local module named reference.
# Load each with its own path, keeping their spinor rules separate.
del sys.modules["reference"]
sys.path.insert(0, str(here.parent / "ew-boson-vertex-reference"))
import bosons as b

v, ref = b.v, b.ref
ref.e, ref.sw, ref.cw, ref.vev = ww.e, ww.sw, ww.cw, ww.vev
v.mass = {k: sqrt(x) for k, x in ww.masses.items()}


def exchange(s):
    """Three spatial sources and one scalar source in four independent slots."""
    # J^0 vanishes for the two on-shell W's, including the longitudinal
    # polarizations. The scalar coefficient multiplies X.Y.
    c = np.zeros((3, 4, 4), complex)
    c[0, 1:, :3] = np.eye(3)*ww.e/s
    c[1, 1:, :3] = np.eye(3)*ww.g*ww.cw/(s-ww.z)
    c[2, 0, 3] = ww.g*sqrt(ww.w)/(s-ww.h)
    return c.reshape(3, 4, 2, 2)


def moments(tensor, shifts, inv, sq, ir=0):
    """Cartesian moments of 1, k0, kx, ky and kz through rank two."""
    # The library's first spatial direction is along the incoming beam.
    I = tensor([r[[0, 3, 1, 2]] for r in shifts], inv, sq, ir)
    result = np.zeros((2, 5, 5), complex)
    for i, j in product(range(5), repeat=2):
        powers = [(i == n)+(j == n) for n in (1, 4, 2, 3)]
        if powers[2] % 2 == 0 and powers[3] % 2 == 0:
            result[:, i, j] = I[:, powers[0], powers[1], powers[2]+powers[3]]
    return result


def two_fermions(tensor, name, beam, energy):
    """Two open fermion links surrounding the neutral interaction."""
    left, right = v.line(0, beam, energy, 1.)
    p, q = left[1], right[1]
    internal = (0., 0., .5) if name == "W" else beam
    source = exchange(energy**2)
    center = [(ref.vertex(field, n, internal[0], *internal), source[i, n], 0)
              for i, field in enumerate(("A", "Z", "h")) for n in range(4) if source[i, n].any()]
    m, f, M = beam[0], internal[0], v.mass[name]
    args = ([-p, -q], [m*m, energy**2, m*m], [M*M, f*f, f*f])
    triangle = moments(tensor, *args)
    # Slots UV, finite and single IR pole. Keep the timelike imaginary pole.
    soft = np.zeros((5, 5), complex)
    modes = list(ref.polarizations(name))
    if name == "A":
        soft = moments(tensor, *args, 1)[1]-triangle[1]
        np.testing.assert_allclose(soft[1:], 0., atol=1.e-13)
    if name in ("W", "Z"):
        modes += [("k", -1/M**2)]
        lp = moments(tensor, [-p], [m*m], [M*M, f*f])
        rq = moments(tensor, [-q], [m*m], [M*M, f*f])
        tadpole = M*M*np.array([1., 1.+np.log(ww.z/(M*M))])
    result = np.zeros((2, 3, 2, 2, 2, 2), complex)
    for n, weight in modes:
        a, left_quotient = v.endpoint(name, n, beam, internal, left)
        d, right_quotient = v.endpoint(name, n, beam, internal, right)
        poly = v.contracted(a, d, center)[0]
        tri = np.einsum("vij,ijabcd->vabcd", triangle, poly)
        ir = np.einsum("ij,ijabcd->abcd", soft, poly)
        if n == "k":
            # Cancel either adjacent denominator or both. The surviving
            # momentum runs on the opposite side in a single cancellation.
            l = v.contracted(left_quotient, d, center)[0]
            r = v.contracted(a, right_quotient, center)[0]
            both = v.contracted(left_quotient, right_quotient, center)[0]
            result[1, :2] += weight*(np.einsum("vi,iabcd->vabcd", rq[:, 0], l)
                                    + np.einsum("vi,iabcd->vabcd", lp[:, 0], r)
                                    + np.einsum("v,abcd->vabcd", tadpole, both))
            for k in (np.array([7., 39., -21., 126.]), np.array([-93., -87., 5., 22.])):
                raw = v.contracted(v.raw_ends(k, name, n, beam, internal, left),
                                   v.raw_ends(k, name, n, beam, internal, right), center)[0]
                dl, dr = (ww.dot(x-k, x-k)-f*f for x in (p, q))
                u = np.r_[1., k]
                divided = np.einsum("i,j,ijabcd->abcd", u, u, poly)
                divided += np.einsum("i,iabcd->abcd", u, dl*l + dr*r) + dl*dr*both
                np.testing.assert_allclose(raw, divided, rtol=1.e-12, atol=2.e-13*np.max(abs(raw)))
        else:
            result[0, :2] += weight*tri
            result[0, 2] += weight*ir
        result[1, :2] += weight*tri
        result[1, 2] += weight*ir
        # Continue the angular pair and, on a metric vector, the second
        # enclosing trace. A mass projection contributes only one pair.
        powers = 1 if n == "k" or name == "h" else 2

        def continued(D):
            factors = np.array([(D-2)/2]*3+[D/4]).reshape(2, 2)
            return tri[0]*factors**powers

        result[1, 1] += weight*(continued(3)-continued(5))
    return ww.C*result.reshape(2, 3, 2, 2, 4)


def unreduced(tensor, name, beam, energy):
    """Independent check retaining every power in the longitudinal products."""
    left, right = v.line(0, beam, energy, 1.)
    internal = (0., 0., .5) if name == "W" else beam
    m, f, M = beam[0], internal[0], v.mass[name]
    I = tensor([-s[[0, 3, 1, 2]] for _, s in (left, right)],
               [m*m, energy**2, m*m], [M*M, f*f, f*f])
    # Order the four sources as scalar, Jz, Jx, Jy. Then the transverse
    # slots are 2 and 3 in both the momenta and the spectator currents.
    source = exchange(energy**2).reshape(3, 4, 4)[:, :, [3, 2, 0, 1]].reshape(3, 4, 2, 2)
    center = [(ref.vertex(field, n, internal[0], *internal), source[i, n], 0)
              for i, field in enumerate(("A", "Z", "h")) for n in range(4) if source[i, n].any()]

    def legs(state):
        # Keep all four open vector components. Form the links directly
        # at k=0 and at four basis momenta to extract the affine terms.
        momenta = np.vstack([np.zeros(4), energy*np.eye(4)[[0, 3, 1, 2]]])
        ends = np.array([[v.raw_ends(t, name, n, beam, internal, state)
                          for t in momenta] for n in (0, 3, 1, 2)])
        ends[:, 1:] = (ends[:, 1:]-ends[:, :1])/energy
        return ends

    raw = v.contracted(legs(left), legs(right), center)[0].reshape(4, 5, 4, 5, 2, 2, 4)
    result = np.zeros((2, 2, 4, 2, 2), complex)
    for axis in (2, 3):
        slots = [0, 1, 2, 1+axis]
        X = raw[:, slots][:, :, :, slots]
        for full in (False, True):
            P = ww.projector(ww.polynomial(axis), name, full)
            poly = np.einsum("iajbuvh,cdij->abcdhuv", X, P)
            result[int(full)] += ww.average(I, poly, 4, axis, full)
    result[1, 1] -= result[0, 0]*np.array([.5, 1., 1., 1.])[:, None, None]
    return ww.C*result.transpose(0, 1, 3, 4, 2)[..., [2, 3, 1, 0]]


def two_bosons(tensor, beam, energy, rotate):
    """Evaluate the unreduced polynomials through rank six."""
    m = beam[0]
    basis = b.axes(1., rotate)
    states = v.line(0, beam, energy, 1.)
    p, q = (basis @ momentum for _, momentum in states)
    sources = np.einsum("ij,xjab->xiab", basis, exchange(energy**2))
    total = np.zeros((2, 3, 2, 2, 2, 2), complex)
    for X, Y in [("W", "W"), *product(("h", "Z"), repeat=2)]:
        f = 0. if X == "W" else m
        loop = b.open_line(X, Y, beam, f, states, basis)
        if rotate:
            offset = p
            I = tensor([p-q, p], [energy**2, m*m, m*m], [ww.masses[X], ww.masses[Y], f*f])
        else:
            offset = np.zeros(4)
            I = tensor([-p, -q], [m*m, energy**2, m*m], [f*f, ww.masses[X], ww.masses[Y]])
        for full in (False, True):
            total[int(full), :2] += b.evaluate(X, Y, loop, sources, p, q, beam[2], I, full, offset)
    return ww.C*total.reshape(2, 3, 2, 2, 4)


def helicity_rows(m, energy, cosine, terms):
    E = energy/2
    s = energy**2
    k = sqrt(E*E-ww.w)
    p1 = np.array([E, 0., 0., sqrt(E*E-m*m)])
    p3 = np.array([E, k*sqrt(1-cosine**2), 0., k*cosine])
    p4 = ww.metric*p3
    t = p1-p3
    r = s/(2*m*m)-1
    factor = ww.C*ww.e**2
    eikonal = 2*factor*(acosh(r)-1j*pi)/sqrt(1.-1./r**2)
    for helicity in ww.helicities:
        a, anti, c, d = helicity
        u, vbar = ww.spinors(E, m, a, anti)
        X, Y = ww.WW(E, k, cosine, c, d)
        L, R = vbar[0] @ ww.sigma @ u[0], vbar[1] @ ww.adj @ u[1]
        S = vbar[0] @ u[1]+vbar[1] @ u[0]
        xy = ww.dot(X, Y)
        J = (p3-p4)*xy + 2*ww.dot(X, p4)*Y - 2*ww.dot(Y, p3)*X
        np.testing.assert_allclose(J[0], 0., atol=2.e-12)
        vector = -ww.e**2*((L+R) @ J)/s + ww.g**2*((-.5*L+ww.sw**2*(L+R)) @ J)/(s-ww.z)
        scalar = m/ww.vev*S*ww.g*sqrt(ww.w)*xy/(s-ww.h)
        charged = -ww.gw**2*(vbar[0] @ ww.matrix(Y) @ ww.matrix(t, ww.adj)
                             @ ww.matrix(X) @ u[0])/ww.dot(t, t)
        born = vector + scalar + charged
        # The first two inner slots are the row and column helicities.
        amp = terms[..., int(anti > 0), int(a > 0), :] @ np.r_[J[1:], xy]
        photon = amp[2]
        np.testing.assert_allclose(photon[:, 2], eikonal*(vector+scalar), atol=1.e-13, rtol=1.e-11)
        np.testing.assert_allclose(photon[:, 0], factor*(vector+4*scalar), atol=1.e-14)
        np.testing.assert_allclose(photon[1, 1]-photon[0, 1], -factor*(2*vector+4*scalar), atol=1.e-14)
        np.testing.assert_allclose(born.imag, 0., atol=1.e-14)
        np.testing.assert_allclose(amp[:, :, 0].imag, 0., atol=1.e-13)
        yield helicity, born.real, amp


def generate(tensor, output):
    keys = ["beam", "energy", "cosine", "h1", "h2", "h3", "h4", "born"]
    columns = ["_".join(fields) for fields in product(["fermion", "boson"], ["dual", "full"], ["uv", "re", "im"])]
    columns += ["_".join(fields) for fields in product(["photon"], ["dual", "full"], ["uv", "re", "im", "ir_re", "ir_im"])]
    change = np.zeros(2)
    with output.open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(keys+columns)
        for label, energy in product(("e", "x"), [400, 500, 750]):
            m = float(ww.inputs["Me"]) if label == "e" else 35.
            beam = (m, -1., -.5)
            fermion = 0.
            raw = np.zeros((2, 3, 2, 2, 4), complex)
            for name in ("Z", "W", "h"):
                divided = two_fermions(tensor, name, beam, energy)
                fermion += divided
                if name == "h":
                    raw += divided
                else:
                    direct = unreduced(tensor, name, beam, energy)
                    np.testing.assert_allclose(direct, divided[:, :2], atol=1.e-15, rtol=1.e-10)
                    raw[:, :2] += direct
            photon = two_fermions(tensor, "A", beam, energy)
            boson = two_bosons(tensor, beam, energy, False)
            rotated = two_bosons(tensor, beam, energy, True)
            for cosine in (-.64, .3, .79):
                direct = np.array([fermion, boson, photon])
                other = np.array([raw, rotated, photon])
                rows = helicity_rows(m, energy, cosine, direct)
                check = helicity_rows(m, energy, cosine, other)
                for (helicity, born, amp), (_, _, replay) in zip(rows, check):
                    np.testing.assert_allclose(amp, replay, rtol=1.e-10, atol=1.e-12)
                    change = np.maximum(change, np.max(abs(amp-replay)[:2], axis=(1, 2)))
                    row = [label, energy, cosine, *helicity, born]
                    for i, part in enumerate(amp):
                        for uv, val, ir in part:
                            row.extend([uv.real, val.real, val.imag])
                            if i == 2:
                                row.extend([ir.real, ir.imag])
                    writer.writerow(row)
    print(f"Maximum change retaining both longitudinal products {change[0]:.3g}")
    print(f"Maximum change under transverse rotation and rerouting {change[1]:.3g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(ww.tensors(args.library), args.output)
