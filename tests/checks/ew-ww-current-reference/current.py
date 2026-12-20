#!/usr/bin/env python3
"""Feynman check of the charged vertices, internal neutrino and external shifts."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product
from math import acosh, sqrt, tanh
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "ew-pair-weak-reference"))
import shifts as ctref
sys.path.insert(0, str(here.parent / "ew-ww-reference"))
from reference import (e, g, C, cw, sw, w, z, h, vev, inputs, helicities,
                       spinors, WW, sigma, adj, matrix, dot, metric)

ctref.mp.mp.dps = 55
G = np.diag(metric)
unit = np.eye(2)
gw = g/sqrt(2)
nu = g/(2*cw)
lepton = np.array([g/cw*(-.5+sw*sw), g*sw*sw/cw])
masses = {"Z": z, "W": w, "h": h, "A": 0.}


def tensors(path):
    lib = ct.CDLL(str(path.resolve()))
    lib.start.argtypes = [ct.c_double]
    lib.start.restype = ct.c_int
    if lib.start(z) != 113:
        raise RuntimeError("Use 113-bit COLLIER")
    doubles = np.ctypeslib.ndpointer(float, flags="C_CONTIGUOUS")
    lib.moments.argtypes = [ct.c_int, doubles, doubles, doubles,
                            np.ctypeslib.ndpointer(complex, shape=(2, 7, 7, 7), flags="C_CONTIGUOUS")]
    lib.moments.restype = ct.c_int

    lib.pole.argtypes = [ct.c_double]
    lib.pole.restype = None

    def tensor(shifts, inv, sq, ir=0):
        lib.pole(ir)
        m = np.empty((2, 7, 7, 7), complex)
        code = lib.moments(len(sq), np.array(shifts, float), np.array(inv, float),
                           np.array(sq, float), m)
        if code or not np.isfinite(m).all():
            raise ArithmeticError(f"COLLIER failure {code} at {inv}, squared masses {sq}")
        if len(sq) == 3:
            np.testing.assert_allclose(m[0, 2, 0, 0], .25, rtol=1.e-14)
            np.testing.assert_allclose(m[0, 0, 2, 0], -.25, rtol=1.e-14)
        else:
            np.testing.assert_allclose(m[0, 0, 0, 0], 1., rtol=1.e-14)
        return m
    return tensor


@lru_cache(None)
def radial(rank):
    # Integrate monomials in 1, k0, k1 and one transverse component.
    letters = np.indices((4,)*rank)
    powers = tuple((letters == n).sum(axis=0) for n in (1, 2, 3))
    n = powers[2]//2
    restore = np.array([1., 2., 8/3, 16/5])[n]
    eps = -restore*np.array([0., 1., 3/2, 11/6])[n]
    return powers, restore, eps


def average(moments, raw, rank, axis, full):
    # Restore the D-2 transverse radial moment from one axial moment.
    # At most one direction is selected by the W polarization. Preserve
    # its projection along k with probability 1/(D-2). With the other
    # weight the direction is orthogonal. For the bubble there is no W.
    powers, restore, eps = radial(rank)
    samples = moments[(slice(None), *powers)]
    summation = (tuple(range(1, rank+1)), tuple(range(rank)))
    weight = samples*restore/2
    result = np.tensordot(weight, raw, axes=summation)
    if full:
        change = np.tensordot(samples*eps/2, raw, axes=summation)
        result[1] += change[0]
        if rank != 3:
            result[1, axis] += result[0, axis]
            result[1, 5-axis] -= result[0, 5-axis]
    return result


def frame(t, W, rotate):
    # Keep the spacelike neutrino along axis 1. Boost axis 0 until
    # the external W is also in the 01 plane.
    e1 = t/sqrt(-dot(t, t))
    temp = W + dot(W, e1)*e1
    e0 = temp/sqrt(dot(temp, temp))
    a = np.array([0., e1[3], 0., -e1[1]])
    e2 = e0[0]*a
    e2[0] = -dot(a, e0)
    base = np.array([e0, e1, e2, [0., 0., 1., 0.]])
    if rotate:
        base[2:] = np.array([[.6, .8], [-.8, .6]]) @ base[2:]
    np.testing.assert_allclose(base @ G @ base.T, G, atol=1.e-13)
    return base


def polynomial(axis):
    # Coefficients of the loop momentum along the four letters.
    k = np.eye(4)[[0, 0, 1, axis]]
    k[0] = 0.
    return k


def projector(x, particle, full):
    P = np.zeros((4, 4, 4, 4))
    if particle == "h":
        P[0, 0, 0, 0] = 1.
    else:
        P[0, 0] = G
        if full and particle != "A":
            P -= np.einsum("ai,bj->abij", x, x)/masses[particle]
    return P


def basis(tetrad, chirality):
    return np.einsum("ij,jab->iab", tetrad, adj if chirality else sigma)


def fermions(tensor, first, sq, m, q, p, base, i, j):
    # q on the left and p on the right follow the lepton arrow.
    # The internal Z carries k. The W connects q-k and p-k.
    left, right = (0., m) if first else (m, 0.)
    coupling = gw*nu*lepton[j if first else i]
    I = tensor([-q, -p], sq, [z, left**2, right**2])
    result = np.zeros((2, 2, 4, 2, 2), complex)
    for axis in (2, 3):
        k = polynomial(axis)
        shift = np.array([1., 0., 0., 0.])
        def link(mass, momentum, right_handed):
            if right_handed:
                return mass*shift[:, None, None]*unit
            return np.einsum("ij,jab->iab", shift[:, None]*momentum-k, basis(base, 1))

        X = basis(base, i)[:, None] @ link(left, q, i)[None]
        Y = link(right, p, j)[:, None] @ basis(base, j)[None]
        middle = basis(base, 0)
        raw = np.einsum("iauv,hvr,bjrs->ijabuhs", X, middle, Y, optimize=True)
        for full in (False, True):
            poly = np.einsum("ijabuhs,cdij->abcdhus", raw, projector(k, "Z", full))
            result[int(full)] += average(I, poly, 4, axis, full)
    # The direct metric around the two momenta gives a second 2-D,
    # besides the angular pair already included in the average. No mass
    # term has a UV pole on this direct metric contraction.
    result[1, 1] -= result[0, 0]
    return coupling*result


def bosons(tensor, first, part, sq, m, q, p, base, i, j, ir=0):
    # The central boson momenta x, y and the observed W momentum z
    # are all outgoing. Their order is left, right, external.
    l, r, mu, fermion_end, strength = {
        "charged": ("W", "Z", m, lepton[j if first else i], -g*cw),
        "neutral": ("Z", "W", 0., nu, g*cw),
        "photon":  ("W", "A", m, -e, -e),
        "scalar":  ("W", "h", m, m/vev, -g*sqrt(w)),
    }[part]
    if not first:
        l, r = r, l
    scalar = part == "scalar"
    I = tensor([-q, -p], sq, [mu*mu, masses[l], masses[r]], ir)
    output = np.zeros((2, 2, 4, 2, 2), complex)
    for axis in (2, 3):
        k = polynomial(axis)
        x, y = -k, k.copy()
        x[0], y[0] = q, -p
        W = -x-y
        L = basis(base, i)
        R = basis(base, j)
        if l == "h":
            L[0] = unit
        if r == "h":
            R[0] = unit
        a, b = i ^ (l == "h"), j ^ (r == "h")
        if a == b:
            K = np.einsum("ij,jab->iab", k, basis(base, 1-a))
        else:
            K = np.zeros((4, 2, 2), complex)
            K[0] = mu*unit
        line = np.einsum("iuv,avt,jts->aijus", L, K, R, optimize=True)
        if scalar:
            T = np.zeros((4, 4, 4, 4))
            if l == "h":
                T[0, 0, :, :] = strength*G
            else:
                T[0, :, 0, :] = strength*G
        else:
            trace = strength*np.einsum("ij,ak->aijk", G, (x-y)*metric)
            T = trace + strength*(np.einsum("jk,ai->aijk", G, (y-W)*metric)
                                  + np.einsum("ki,aj->aijk", G, (W-x)*metric))
        for full in (False, True):
            A = projector(x, l, full)
            B = projector(y, r, full)
            raw = np.einsum("aijuv,bcim,dejn,fmnh->abcdefhuv", line, A, B, T, optimize=True)
            value = average(I, raw, 6, axis, full)
            if full and not scalar:
                # Only the direct metric gives a free dimension. The
                # enclosing trace gives D for mass, 2-D for momentum.
                change = -line if a == b else -.5*line
                pair = np.einsum("aijuv,im,jn,fmnh->afhuv", change, G, G, trace)
                weight = I[(0, *radial(2)[0])]*radial(2)[1]/2
                value[1] += np.einsum("af,afhuv->huv", weight, pair)
            output[int(full)] += value
    return gw*fermion_end*output


@lru_cache(None)
def external(beam):
    # No counterterm for the internal neutrino field survives. The
    # two charged vertices give 2 dg/g and two external pairs give
    # one W and one left lepton residue. Closed fermions are separate.
    u, mp, c = ctref.unitary, ctref.mp, ctref
    mass = c.fermions[beam][0]
    t = u.counterterms()
    k = u.prefactor
    weak = c.external(beam, "U")[1]
    a = mass**2
    B = u.bubble(a, a, 0)
    Q = B.value - u.A(a)/(2*a)
    dQ = (B.value-2*Q)/(2*a) + B.slope
    photon = k*(2*Q-c.dim(Q)+2*a*(2*dQ-c.dim(dQ)+c.dim(B.slope)))
    exact = -k*c.Terms(1, 2, 4+3*mp.log(u.mu2/a))
    for key in ("uv", "ir", "finite"):
        if abs(getattr(photon-exact, key)) > 1.e-30:
            raise ArithmeticError("Incorrect photonic field shift")
    dW = t["dZ_WW"]
    # Recover the W residue from below threshold. For s=w(1-delta)
    # the on-shell limit of the difference quotient of B0(s;w,0)
    # is -log(delta)/w. Convert that logarithm to a dimensional pole.
    delta = mp.mpf("1.e-21")
    slope = (u.sigma("WW", u.w)-u.sigma("WW", u.w*(1-delta)))/(delta*u.w)
    finite = slope.finite - 2*dW.ir*(1 + mp.log(u.mu2/u.w)/2 - mp.log(delta))
    if max(abs(dW.uv+slope.uv), abs(dW.finite+finite), abs(dW.ir+2*k)) > 1.e-18:
        raise ArithmeticError("Incorrect W pole derivative")
    shift = dW + weak + photon + 2*t["dg_over_g"]
    return np.array([shift.uv, mp.re(shift.finite), 0., shift.ir], float)


def neutrino(tensor, momentum, m):
    # Neutrino of momentum t in a frame with t=(0,sqrt(-t^2),0,0).
    t = dot(momentum, momentum)
    q = np.array([0., sqrt(-t), 0., 0.])
    total = np.zeros((2, 2, 2, 2), complex)
    for mass, field, coupling in [(m, "W", gw), (0., "Z", nu)]:
        I = tensor([-q], [t], [mass*mass, masses[field]])
        bubble = np.zeros_like(total)
        for axis in (2, 3):
            k = polynomial(axis)
            x = -k
            x[0] = q
            K = np.einsum("ij,jab->iab", k, adj)
            line = np.einsum("iuv,avt,jts->aijus", sigma, K, sigma)
            for full in (False, True):
                poly = np.einsum("aijus,bcij->abcus", line, projector(x, field, full))
                bubble[int(full)] += average(I, poly, 3, axis, full)
        bubble[1, 1] -= bubble[0, 0]
        total += coupling**2*bubble
    # The insertion has no mass. Its only allowed structure is q.
    reduced = total @ matrix(q, adj)/t
    X = np.trace(reduced, axis1=2, axis2=3)/2
    np.testing.assert_allclose(reduced, X[..., None, None]*unit, atol=1.e-12)
    return X


def current(tensor, t, W, m, first, rotate):
    base = frame(t, W, rotate)
    convert = G @ base @ G

    def projected(momentum):
        x = convert @ momentum
        np.testing.assert_allclose(x[2:], 0., atol=1.e-11)
        x[2:] = 0.
        return x

    q, p = (t, t+W) if first else (t-W, t)
    q2, p2 = (dot(t, t), m*m) if first else (m*m, dot(t, t))
    q, p = projected(q), projected(p)
    sq = [q2, w, p2]
    # Slots 0-3 hold the weak vertices. Slot 4 is reserved for the
    # neutrino insertion. Vary the single IR pole in slots 5 and 6.
    result = np.zeros((7, 2, 2, 2, 4, 2, 2), complex)
    for spin in range(2):
        i, j = (0, spin) if first else (spin, 0)
        result[0, :, :, spin] = fermions(tensor, first, sq, m, q, p, base, i, j)
        for n, part in enumerate(("charged", "neutral", "scalar"), 1):
            if spin and part == "neutral":
                continue
            result[n, :, :, spin] = bosons(tensor, first, part, sq, m, q, p, base, i, j)
        for ir in range(2):
            result[5+ir, :, :, spin] = bosons(tensor, first, "photon", sq, m, q, p, base, i, j, ir)
    return np.einsum("cdvshab,hn->cdvsnab", result, convert)


def ultraviolet(mass, t, tree, flip):
    # Independent pole decomposition in the basis explained in README.
    # flip carries the sum over both positions of the corrected vertex.
    S, c2 = sw**2, cw**2
    a, b = .5-S, 13/6-3/(4*c2)
    p, r = t/w, mass*mass/w
    entries = (
        -.25*a*p + r/8,
        a*(b+p/2) + (-a-c2/4+1/8)*r,
        b/2 + c2*p/4 + r/4,
        r/8,
        -3*p/16 + 3*r/8,
        S*(19/6+p/2-r),
        -(17/6+2*S+(1-c2/2)*r)/2,
    )
    changes = (-1/8, (.5-2*S)/4, 1/8, -1/8, 0., S/2, 0.)
    return C*g*g*(2*tree*np.array(entries) + flip*np.array(changes))


def point(tensor, mass, energy, cosine, rotate=False):
    E = energy/2
    s = energy**2
    p1 = np.array([E, 0, 0, sqrt(E*E-mass*mass)])
    k = sqrt(E*E-w)
    p3 = np.array([E, k*sqrt(1-cosine**2), 0, k*cosine])
    p4 = metric*p3
    T = p1-p3
    t = dot(T, T)
    N = matrix(T, adj)
    minus = current(tensor, T, p3, mass, True, rotate)
    plus = current(tensor, T, p4, mass, False, rotate)
    bubble = neutrino(tensor, T, mass)
    angle = acosh(dot(p1, p3)/(mass*sqrt(w)))
    soft = 4*e**2*C*angle/tanh(angle)
    for helicity in helicities:
        a, b, c, d = helicity
        u, v = spinors(E, mass, a, b)
        X, Y = WW(E, k, cosine, c, d)
        L = v[0] @ sigma @ u[0]
        R = v[1] @ adj @ u[1]
        J = (p3-p4)*dot(X, Y)+2*dot(X, p4)*Y-2*dot(Y, p3)*X
        photon = -e**2*((L+R) @ J)/s
        neutral = g**2*((-.5*L+sw**2*(L+R)) @ J)/(s-z)
        scalar = mass/vev*(v[0] @ u[1]+v[1] @ u[0])*g*sqrt(w)*dot(X, Y)/(s-h)
        U, V = matrix(X) @ u[0], v[0] @ matrix(Y)
        tree = -gw**2*(V @ N @ U)/t
        born = photon+neutral+scalar+tree
        right = np.einsum("a,cdvshab,h,sb->cdv", V @ N, minus, X, u)
        left = np.einsum("sa,cdvshab,h,b->cdv", v, plus, Y, N @ U)
        amplitude = -gw*(left + right)/t
        amplitude[4] = tree*bubble
        amplitude *= C
        np.testing.assert_allclose(born.imag, 0., atol=1.e-14)
        np.testing.assert_allclose(amplitude[6, 1, 1]-amplitude[5, 1, 1],
                                   soft*tree, rtol=1.e-11, atol=1.e-13)
        flip = -gw**2*mass/w*(V @ matrix(X, adj) @ u[1] + v[1] @ matrix(Y, adj) @ U)
        pred = ultraviolet(mass, t, tree, flip)
        np.testing.assert_allclose(amplitude[:6, 1, 0], pred[:6], rtol=1.e-11, atol=1.e-13)
        yield helicity, born, tree.real, amplitude


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--quick", action="store_true", help="skip the transverse rotation check")
    args = parser.parse_args()
    tensor = tensors(args.library)
    keys = ["beam", "energy", "cosine", "h1", "h2", "h3", "h4", "born"]
    parts = ["fermion", "charged", "neutral", "scalar", "self"]
    columns = ["_".join(fields) for fields in product(parts, ["dual", "full"], ["uv", "re", "im"])]
    columns += ["_".join(fields) for fields in product(["photon"], ["dual", "full"], ["uv", "re", "im", "ir"])]
    columns += ["external_"+x for x in ["uv", "re", "im", "ir"]]
    worst = local = 0.
    with args.output.open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(keys+columns)
        for beam, energy, cosine in product(("e", "x"), [400, 500, 750], [-.64, .3, .79]):
            m = float(inputs["Me"]) if beam == "e" else 35.
            a = energy**2/4
            t = m*m+w-2*(a-sqrt((a-w)*(a-m*m))*cosine)
            shift = external(beam)
            np.testing.assert_allclose(shift[0], ultraviolet(m, t, 1., 0.)[-1], atol=1.e-15, rtol=0.)
            np.testing.assert_allclose(shift[3], -4*e**2*C, atol=1.e-15, rtol=0.)
            data = list(point(tensor, m, energy, cosine))
            if not args.quick:
                rotated = list(point(tensor, m, energy, cosine, True))
                for (_, _, _, A), (_, _, _, B) in zip(data, rotated):
                    worst = max(worst, np.max(np.abs(A-B)))
                    np.testing.assert_allclose(A, B, rtol=1.e-10, atol=1.e-12)
            for helicity, born, tree, amp in data:
                np.testing.assert_allclose(amp[:, :, 0].imag, 0., atol=1.e-12)
                # The t-channel subset has a local UV pole. Test it
                # after adding the external shifts. Keep it in the table.
                uv = np.sum(amp[:6, 1, 0]) + tree*shift[0]
                rem = uv - 3*C*g*g*t*tree/(8*w)
                local = max(local, abs(rem))
                np.testing.assert_allclose(rem, 0., atol=1.e-12)
                row = [beam, energy, cosine, *helicity, born.real]
                for uv, val in amp[:5].reshape(-1, 2):
                    row.extend([uv.real, val.real, val.imag])
                for (uv, val), (_, varied) in zip(amp[5], amp[6]):
                    ir = varied-val
                    np.testing.assert_allclose(ir.imag, 0., atol=1.e-12)
                    row.extend([uv.real, val.real, val.imag, ir.real])
                row.extend(tree * shift)
                writer.writerow(row)
    print(f"Maximum departure from local UV form {local:.3g}")
    if not args.quick:
        print(f"Maximum change under transverse rotation {worst:.3g}")
