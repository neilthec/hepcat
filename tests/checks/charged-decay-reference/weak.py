#!/usr/bin/env python3
"""Signed unitary-gauge Feynman check of the charged-current decays."""
import argparse
import csv
from functools import lru_cache
from itertools import product
from math import sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
from charged import (b, v, ref, ww, ew, mp, species, species64, colors, inputs, common,
                     ct_array, external, massless_shifts, two_fermions)

mw = sqrt(ww.w)
parents = [("W+", up, down) for up, down in
           (("ne", "e"), ("nm", "m"), ("nl", "l"), ("u", "d"), ("c", "s"))]
parents += [("W-", down, up) for _, up, down in parents]
parents += [("t", "b", "t"), ("T", "t", "b")]


def states(parent, left, right):
    """Follow the arrow from the right spinor to the left one."""
    m, M = left[0], right[0]
    if parent.startswith("W"):
        E = (ww.w+m*m-M*M)/(2*mw)
        k = sqrt((E-m)*(E+m))
        row = ref.external(E, m, 1.)[0]
        col = ref.external(mw-E, M, 1.)[1]
        return [(row, np.array([E, 0., 0., k])), (col, np.array([E-mw, 0., 0., k]))]
    mt, mb = max(m, M), min(m, M)
    E = (mt*mt+mb*mb-ww.w)/(2*mt)
    k = sqrt((E-mb)*(E+mb))
    if parent == "t":
        return [(ref.external(E, mb, 1.)[0], np.array([E, 0., 0., k])),
                (ref.external(mt, mt, 1.)[0], np.array([mt, 0., 0., 0.]))]
    return [(ref.external(mt, mt, -1.)[1], np.array([-mt, 0., 0., 0.])),
            (ref.external(E, mb, -1.)[1], np.array([-E, 0., 0., -k]))]


def boson_ends(X, Y, left, right, internal, pair, basis):
    """Form each external link in a Cartesian basis, then rotate all three slots."""
    raw = np.zeros((5, 4, 4, 2, 2), complex)
    f = internal[0]
    for i in range(1 if X == "h" else 4):
        a = ref.vertex(X, i, left[0], f, *left[1:])
        for j in range(1 if Y == "h" else 4):
            c = ref.vertex(Y, j, f, right[0], *right[1:])
            raw[:, i, j] = ref.line(pair[0][0], pair[1][0], a, c, f, np.zeros(4), 1)
    affine = np.eye(5)
    affine[1:, 1:] = basis
    return np.einsum("pi,qj,rk,ijkab->pqrab", affine, basis, basis, raw, optimize=True)


def bosons(tensor, X, Y, left, right, pair, basis, reroute):
    """Two boson propagators incident on the external W and one spinor link."""
    p, q = (basis @ s for _, s in pair)
    internal = right if X == "W" else left
    m, f, M = left[0], internal[0], right[0]
    scalar = "h" in (X, Y)
    light = "A" in (X, Y)
    if light and internal[1] == 0 or scalar and f == 0:
        return np.zeros((3, 4, 2, 2), complex)
    if reroute:
        args = ([p-q, p], [ww.w, M*M, m*m], [ww.masses[X], ww.masses[Y], f*f])
        offset = p
    else:
        args = ([-p, -q], [m*m, ww.w, M*M], [f*f, ww.masses[X], ww.masses[Y]])
        offset = np.zeros(4)
    integrals = tensor(*args)
    moments = np.zeros((3, 7, 7, 7), complex)
    moments[:2] = integrals
    if light:
        moments[2] = tensor(*args, ir=1)[1]-integrals[1]
    line = boson_ends(X, Y, left, right, internal, pair, basis)
    result = np.zeros((3, 4, 2, 2), complex)
    for axis in (2, 3):
        k = ww.polynomial(axis)
        x, y = -k, k.copy()
        x[0], y[0] = p-offset, offset-q
        z = -(x+y)
        L = line[[0, 1, 2, axis+1]]
        L[0] += offset[0]*line[1]+offset[1]*line[2]
        P, Q = ww.projector(x, X, True), ww.projector(y, Y, True)
        if scalar:
            T = np.zeros((4, 4, 4, 4))
            if X == "h":
                T[0, 0] = -ww.g*mw*ww.G
            else:
                T[0, :, 0, :] = -ww.g*mw*ww.G
        else:
            coupling = (ww.e if light else ww.g*ww.cw)*(left[1]-right[1])
            if X == "W":
                coupling *= -1
            trace = coupling*np.einsum("ij,ak->aijk", ww.G, (x-y)*ww.metric)
            T = trace+coupling*(np.einsum("jk,ai->aijk", ww.G, (y-z)*ww.metric)
                                +np.einsum("ki,aj->aijk", ww.G, (z-x)*ww.metric))
        raw = np.einsum("aijuv,bcim,dejn,fmnh->abcdefhuv", L, P, Q, T, optimize=True)
        value = ww.average(moments, raw, 6, axis, True)
        if not scalar:
            # The direct spin trace is D on a mass and 2-D on momentum.
            change = -L
            change[0] += .5*line[0]
            closed = np.einsum("aijuv,im,jn,fmnh->afhuv", change, ww.G, ww.G, trace)
            weight = integrals[(0, *ww.radial(2)[0])]*ww.radial(2)[1]/2
            value[1] += np.einsum("af,afhuv->huv", weight, closed)
        result += value
    return ww.C*result


def vertex(tensor, parent, first, second, reroute):
    left, right = map(species64, (first, second))
    pair = states(parent, left, right)
    basis = b.axes(1., reroute)
    born = np.array([pair[0][0][0].T.conj() @ ww.matrix(axis) @ pair[1][0][0]
                     for axis in basis])*ww.gw
    weak = np.zeros((3, 4, 2, 2), complex)
    photo = np.zeros_like(weak)
    for name in ("A", "Z", "h"):
        if name != "Z" and not left[0]*right[0]:
            continue
        term = two_fermions(tensor, "W", mw, name, left, left, pair, basis, right)
        if name == "A":
            photo = term
        else:
            weak += term
    for field in ("A", "Z", "h"):
        for X, Y in (("W", field), (field, "W")):
            weak += bosons(tensor, X, Y, left, right, pair, basis, reroute)
    unrotate = b.axes(1., False) @ basis.T
    return [np.einsum("ij,...jab->...iab", unrotate, a) for a in (born, weak, photo)]


@lru_cache(None)
def residue(field, scale, qcd):
    m, charge, _ = species[field]
    u, t = common(scale)
    if m:
        coupling = 4*inputs["GG"]**2/3 if qcd else (charge*ew.e)**2
        shift = massless_shifts(m, coupling, scale)[1]
        if not qcd:
            shift += external(field, scale)[1]
        return shift
    # Zero-mass pole on the left neutrino. Integrate its vector moment directly.
    delta = ew.Terms()
    charged = species[field[1:]][0]
    for a, b2, g2 in [(charged**2, ew.w, ew.e**2/(2*ew.sw**2)),
                      (0, ew.z, ew.e**2/(4*ew.sw**2*ew.cw**2))]:
        B = u.bubble(0, a, b2).value
        Q = ew.Terms(.5, 0, mp.quad(lambda x: x*mp.log(u.mu2/(a*(1-x)+b2*x)), [0, 1]))
        delta += ew.C*g2*(2*Q-ew.dim(Q)+B+(u.A(a)+a*(B-Q))/b2)
    return delta


def counterterm(first, second, scale, qcd):
    term = (residue(first, scale, qcd)+residue(second, scale, qcd))/2
    if not qcd:
        _, t = common(scale)
        term += t["de_over_e"]-t["ds_over_s"]+t["dZ_WW"]/2
    return ct_array(term)


def polarizations(parent, first, second, data):
    """Contract the W after the tensor integration."""
    if parent.startswith("W"):
        for i, j in product(range(2), repeat=2):
            yield 2*i-1, 2*j-1, data[..., 1:, i, j]
        return
    p, q = (s for _, s in states(parent, species64(first), species64(second)))
    E, _, _, momentum = q-p
    for i, h in product(range(2), (-1, 0, 1)):
        if h:
            epsilon = np.array([0., 0., -1., -1j*h])/sqrt(2)
        else:
            epsilon = np.array([-momentum, -E, 0., 0.])/mw
        spin = np.einsum("h,...hij->...ij", epsilon, data)
        yield 2*i-1, 2*h, spin[..., i, :] if parent == "t" else spin[..., :, i]


def names(parent, first, second):
    if parent == "t":
        return parent, "b", "W+"
    if parent == "T":
        return parent, "B", "W-"
    return parent, first, second.capitalize()


def generate(library, output):
    tensor = ww.tensors(library)
    lib = ww.ct.CDLL(str(library.resolve()))
    lib.start.argtypes = [ww.ct.c_double]
    lib.start.restype = ww.ct.c_int
    rows, checks, previous, charge_pairs = [], [], {}, {}
    for scale in (1, 2):
        if scale != 1 and lib.start(ww.z*scale**2) != 113:
            raise ValueError("Use 113-bit COLLIER")
        for parent, first, second in parents:
            raw = vertex(tensor, parent, first, second, False)
            tree, weak, photon = raw
            if scale == 1:
                other = vertex(tensor, parent, first, second, True)
                for x, y in zip(raw, other):
                    checks.append(np.max(abs(x-y))/np.linalg.norm(tree))
            weight = colors[first]/3 if parent.startswith("W") else .5
            for qcd in ((False, True) if colors[first] == 3 else (False,)):
                if qcd:
                    charge = ew.e**2*species[first][1]*species[second][1]
                    bare = photon*float(4*inputs["GG"]**2/(3*charge))
                else:
                    bare = weak+photon
                shifts = counterterm(first, second, scale, qcd)
                data = np.concatenate([tree[None], bare])
                for i, j, a in polarizations(parent, first, second, data):
                    born = np.linalg.norm(a[0])
                    if not born:
                        np.testing.assert_allclose(a, 0., atol=1.e-13)
                        continue
                    unit = a[0]/born
                    proper = a[1:] @ unit.conj()
                    checks.append(np.max(abs(a[1:]-np.outer(proper, unit)))/born)
                    ct = shifts*born
                    total = proper+ct
                    checks.extend([abs(total[0])/born, abs(proper[0].imag)/born])
                    key = parent, first, second, qcd, i, j
                    if scale == 1:
                        previous[key] = total
                    else:
                        last = previous[key]
                        checks.extend([abs(last[2]-total[2])/born,
                                       abs(total[1]-last[1]-np.log(4)*last[2])/born])
                    if parent in ("W+", "t"):
                        charge_pairs[scale, first, second, qcd, i, j] = np.r_[born, total]
                    else:
                        a, b = (-j, -i) if parent == "W-" else (-i, -j)
                        opposite = charge_pairs[scale, second, first, qcd, a, b]
                        checks.append(np.max(abs(opposite-np.r_[born, total]))/born)
                    rows.append([*names(parent, first, second), scale*sqrt(ww.z), i, j,
                                 "qcd" if qcd else "ew", weight, born,
                                 proper[0].real, proper[2].real, proper[2].imag,
                                 proper[1].real, proper[1].imag,
                                 ct[0], ct[2], ct[1], total[0].real, total[2].real,
                                 total[2].imag, total[1].real, total[1].imag])
    print(len(rows), "charged-current amplitudes, maximum normalized check", max(checks))
    if len(rows) != 120 or max(checks) > 2.e-10 or not np.isfinite(checks).all():
        raise ValueError("Check charge conjugation, rotation, scale or UV cancellation")
    with output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("parent first second mu h1 h2 group weight born vertex_uv "
                         "vertex_ir_re vertex_ir_im vertex_re vertex_im ct_uv ct_ir ct_re "
                         "uv ir_re ir_im re im").split())
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("output", type=Path)
    options = parser.parse_args()
    generate(options.library, options.output)
