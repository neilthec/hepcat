#!/usr/bin/env python3
"""Signed two-component Feynman check of subthreshold h,Z and t T vertices."""
import argparse
import csv
import ctypes as ct
from itertools import product
from math import asin, log, sqrt, tan
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent/"charged-decay-reference"))
import charged as ch

ww, b = ch.ww, ch.b


def integrals(library, scale):
    lib = ct.CDLL(str(library.resolve()))
    lib.start.argtypes = [ct.c_double]
    lib.start.restype = ct.c_int
    if lib.start(ww.z*scale**2) != 113:
        raise RuntimeError("Expected a binary128 integral library")
    array = np.ctypeslib.ndpointer
    pair = array(complex, shape=(2, 4), flags="C_CONTIGUOUS")
    real = array(float, shape=(3,), flags="C_CONTIGUOUS")
    out = array(complex, shape=(2, 7, 7, 7), flags="C_CONTIGUOUS")
    lib.triangle.argtypes = [pair, real, real, ct.c_double, out]
    lib.triangle.restype = ct.c_int

    def tensor(shifts, inv, sq, ir=0):
        # The left spinor row is built as a dual. Its momentum has the
        # conjugate k in the input column. Undo this for the actual loop.
        p, q = shifts
        m = np.empty((2, 7, 7, 7), complex)
        code = lib.triangle(np.array([p.conj(), q]), np.array(inv), np.array(sq), ir, m)
        if code or not np.isfinite(m).all():
            raise ArithmeticError(f"Triangle status {code} for {inv}, {sq}")
        np.testing.assert_allclose(m[0, 2, 0, 0], .25, atol=1.e-14)
        np.testing.assert_allclose(m[0, 0, 2, 0], -.25, atol=1.e-14)
        return m

    return tensor


def spinors(energy, mass, branch):
    # Both momenta follow the fermion arrow. Continue the two independent
    # solutions of the mass relations to E < m, retaining fg = m.
    E = energy/2
    k = branch*1j*sqrt((mass-E)*(mass+E))
    f = np.sqrt(E+k)
    g = mass/f
    eig = np.array([[0., 1.], [1., 0.]])
    row = (eig*[f.conjugate(), g.conjugate()], eig*[g.conjugate(), f.conjugate()])
    column = (eig*[g, f], -eig*[f, g])
    return ((row, np.array([E, 0., 0., k.conjugate()])),
            (column, np.array([-E, 0., 0., k])))


def projector(name, x):
    metric = ww.projector(x, name, False)
    if name == "h":
        return metric
    return metric-np.einsum("ai,bj->abij", x, x)/ww.masses[name]


def two_bosons(tensor, parent, energy, external, partner, states, basis):
    """Two massive bosons and a fermion with complex external momenta."""
    p, q = (basis @ s for _, s in states)
    m, _, t3 = external
    source = 2 if parent == "h" else 1
    paths = ([("Z", "Z"), ("W", "W"), ("h", "h")] if parent == "h"
             else [("Z", "h"), ("h", "Z"), ("W", "W")])
    result = np.zeros((3, 4, 2, 2), complex)
    for X, Y in paths:
        f = partner[0] if X == "W" else m
        line = b.open_line(X, Y, external, f, states, basis)
        I = tensor([-p, -q], [m*m, energy**2, m*m], [f*f, ww.masses[X], ww.masses[Y]])
        for axis in (2, 3):
            k = ww.polynomial(axis).astype(complex)
            x, y = -k, k.copy()
            x[0], y[0] = p.conj(), -q
            L, R = projector(X, x), projector(Y, y)
            spin = line[[0, 1, 2, axis+1]]
            for slot, T, trace in b.trilinear(X, Y, x, y, -x-y, t3):
                if slot != source:
                    continue
                poly = np.einsum("aijuv,bcim,dejn,fmnh->abcdefhuv", spin, L, R, T, optimize=True)
                block = ww.average(I, poly, 6, axis, True)
                if np.any(trace):
                    # One additional D-dependent trace when the two
                    # metric terms meet at the central interaction.
                    correction = -spin
                    correction[0] += .5*line[0]
                    local = np.einsum("aijuv,im,jn,fmnh->afhuv", correction, ww.G, ww.G, trace)
                    block[1] += ww.average(I, local, 2, axis, False)[0]
                if parent == "Z":
                    block[:, 0] = 0
                result[:2] += block
    return ww.C*result


def project(tensor, parent, field, scale, branch, rotate):
    energy = ch.v.mass[parent]
    external, partner = map(ch.species64, (field, ch.partners[field]))
    states, basis = spinors(energy, external[0], branch), b.axes(1., rotate)
    tree, L, R = ch.currents(parent, external, states, basis)
    weak = two_bosons(tensor, parent, energy, external, partner, states, basis)
    for name in ("W", "h", "Z"):
        f = partner if name == "W" else external
        weak += ch.two_fermions(tensor, parent, energy, name, external, f, states, basis)
    photo = ch.two_fermions(tensor, parent, energy, "A", external, external, states, basis)
    m, q, _ = external
    phi = 2*asin(energy/(2*m))
    ew, qcd = (q*ww.e)**2, float(4*ch.inputs["GG"]**2/3)
    answer = {}
    for group, strength in (("ew", ew), ("qcd", qcd)):
        bare = weak+photo if group == "ew" else qcd/ew*photo
        terms = bare+ch.counterterm(parent, field, scale, L, R, group == "qcd")
        current = np.array([tree, terms[0], terms[2], terms[1]])
        pole = 2*ww.C*strength*(phi/tan(phi)-1)
        np.testing.assert_allclose(current[1], 0, atol=2.e-11)
        np.testing.assert_allclose(current[2], pole*tree, atol=2.e-12)
        # Return the four Cartesian spin components to the original frame.
        current = np.einsum("ij,njab->niab", b.axes(1., False) @ basis.T, current)
        for i, j in product(range(2),repeat=2):
            h, a = 2*i-1, 2*j-1
            direction = np.array([1., 0., 0., 0.]) if parent == "h" else (
                np.array([0., 1., 0., 0.]) if i == j else np.array([0., 0., 1., 1j*h])/sqrt(2))
            value = current[:, :, i, j] @ direction
            np.testing.assert_allclose(np.outer(value, direction.conj()), current[:, :, i, j], atol=1.e-11)
            answer[h, a, group] = value
    return answer


def generate(library, output):
    rows, errors, previous = [], [], {}
    for scale in (1, 2):
        tensor = integrals(library, scale)
        for parent in ("h", "Z"):
            f = "t"
            data = project(tensor, parent, f, scale, 1, False)
            if scale == 1:
                alternate = project(tensor, parent, f, scale, -1, True)
            for (h, j, group), values in data.items():
                born, uv, pole, finite = values
                norm = max(1., abs(born))
                errors.append(abs(uv)/norm)
                if scale == 1:
                    # Reverse the imaginary momentum but retain the same
                    # scalar integrals and causal boundary values.
                    sign = -1 if parent == "Z" and h == j else 1
                    errors.extend(abs(values-sign*alternate[-h,-j,group])/norm)
                    previous[parent,h,j,group] = values
                else:
                    old = previous[parent,h,j,group]
                    errors.append(abs(finite-old[3]-log(4)*old[2])/norm)
                rows.append([parent, f, scale*sqrt(ww.z), h, j, group,
                             *(y for x in values for y in (x.real, x.imag))])
    print(len(rows), "signed coefficients, max UV, spin reversal and scale error", max(errors))
    if len(rows)!=32 or not np.isfinite(errors).all() or max(errors)>1.e-10:
        raise ArithmeticError("Check spin, UV and scale comparisons")
    with output.open("w") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow("parent field mu h1 h2 group born_re born_im uv_re uv_im ir_re ir_im re im".split())
        w.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("table", type=Path)
    options = parser.parse_args()
    generate(options.library, options.table)
