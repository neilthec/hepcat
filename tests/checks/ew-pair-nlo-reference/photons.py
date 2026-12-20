#!/usr/bin/env python3
"""Independent massive QED Feynman check of the photonic part of the EW virtual amplitude."""
import argparse
import csv
import ctypes as ct
from io import StringIO
from itertools import product
from math import acosh, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "ew-weak-vertex-reference"))
import vertex as v
ref = v.ref


def library(path, scale2):
    lib = ct.CDLL(str(path.resolve()))
    lib.start.argtypes = [ct.c_double]
    lib.start.restype = ct.c_int
    if lib.start(scale2) != 113:
        raise ValueError("Use a binary128 COLLIER build")
    ds = np.ctypeslib.ndpointer(float, flags="C_CONTIGUOUS")
    lib.moments.argtypes = [ct.c_int, ds, ds, ds,
                            np.ctypeslib.ndpointer(complex, shape=(3, 5, 5), flags="C_CONTIGUOUS")]
    lib.moments.restype = ct.c_int

    def tensor(shifts, invariants, masses):
        n = len(masses)
        if np.shape(shifts) != (n-1, 4) or len(invariants) != n*(n-1)//2:
            raise ValueError("Inconsistent tensor integral arguments")
        out = np.empty((3, 5, 5), complex)
        code = lib.moments(n, np.array(shifts, float), np.array(invariants, float),
                           np.square(np.array(masses, float)), out)
        if code or not np.isfinite(out).all():
            raise ArithmeticError(f"Integral failure {code} for {invariants} with masses {masses}")
        return out
    return tensor


def exchange(beam, target, energy, z):
    in1, in2 = ref.external(energy/2, beam[0], 1.)
    out3, out4 = ref.external(energy/2, target[0], z)
    born = np.zeros((2, 2, 2, 2, 2), complex)
    for name in v.mass:
        for n, weight in ref.polarizations(name):
            j = ref.paired(in2, v.act(name, n, beam, in1))
            k = ref.paired(out3, v.act(name, n, target, out4))
            born[int(name in ("h", "chi"))] += (weight*np.einsum("ji,kl->ijkl", j, k)
                                                / (energy**2-v.mass[name]**2))
    np.testing.assert_allclose(born.imag, 0., atol=1.e-15)
    return born.real


def vertex(tensor, beam, target, energy, z, leg, trees):
    line, other = (beam, target) if leg == 0 else (target, beam)
    m, charge, _ = line
    left, right = v.line(leg, line, energy, z if leg else 1.)
    spectator = v.line(1-leg, other, energy, 1. if leg else z)
    terms = list(v.exchange(line, other, spectator, energy**2, 1-leg))
    t = tensor([-left[1], -right[1]], [m*m, energy**2, m*m], [0., m, m])
    pol = 0.
    for n, weight in ref.polarizations("A"):
        hl, _ = v.endpoint("A", n, line, line, left)
        hr, _ = v.endpoint("A", n, line, line, right)
        pol += weight*v.contracted(hl, hr, terms)[0]
    coeff = np.einsum("vij,ijabcd->vabcd", t, pol)/(16*pi*pi)
    # Put the two open spin pairs into physical order e-, e+, f, antif.
    coeff = coeff.transpose((0, 2, 1, 3, 4) if leg == 0 else (0, 4, 3, 1, 2))
    vec, scalar = trees
    born = vec + scalar
    unit = (ref.e*charge)**2/(16*pi*pi)
    # On-shell wave and Yukawa shifts, then the HV local rational terms.
    coeff[0] -= unit*(born + 3*scalar)
    coeff[1] -= 2*unit*born
    coeff[2] -= unit*((4 + 3*log(v.mass["Z"]**2/m**2))*(born + scalar) + 2*vec + 4*scalar)
    np.testing.assert_allclose(coeff[0], 0., atol=1.e-17)
    return coeff


def boxes(tensor, beam, target, energy, z, rotate):
    me, m, E = beam[0], target[0], energy/2
    p, k = sqrt(E*E-me*me), sqrt(E*E-m*m)
    in1, in2 = ref.external(E, me, 1.)
    out3, out4 = ref.external(E, m, z)
    p1, p2 = np.array([E, 0., 0., p]), np.array([E, 0., 0., -p])
    spatial = np.array([0, k*sqrt(1-z*z), 0, k*z])
    result = np.zeros((3, 2, 2, 2, 2), complex)
    for sign in (1, -1):
        delta = sign*spatial - np.array([0., 0., 0., p])
        inv = [me*me, m*m, m*m, me*me, -delta @ delta, energy**2]
        shifts = [-p1, delta, p2]
        offset = np.zeros(4)
        if rotate:
            shifts = [p2-delta, -delta, -p1-delta]
            inv = inv[2:4]+inv[:2]+inv[4:]
            offset = -delta
        # Two-photon exchange occurs only once per orientation.
        for A, B in product(v.mass, repeat=2):
            if "A" not in (A, B):
                continue
            masses = (me, v.mass[A], m, v.mass[B])
            t = tensor(shifts, inv, masses[2:]+masses[:2] if rotate else masses)
            for (a, x), (b, y) in product(ref.polarizations(A), ref.polarizations(B)):
                start = ref.vertex(A, a, me, *beam)
                end = ref.vertex(B, b, me, *beam)
                initial = ref.line(in2, in1, end, start, me, offset, 1)
                near, far = ((A, a), (B, b)) if sign == 1 else ((B, b), (A, a))
                left = ref.vertex(*near, m, *target)
                right = ref.vertex(*far, m, *target)
                final = ref.line(out3, out4, left, right, m, sign*(delta+offset), sign)
                result += x*y*np.einsum("aji,vab,bkl->vijkl", initial, t, final)
    return result/(16*pi*pi)


def soft_pole(beam, target, energy, z):
    """Independent massive eikonal prediction including the time-like phase."""
    me, qe, _ = beam
    m, q, _ = target
    E = energy/2
    kz = sqrt((E**2-me**2)*(E**2-m**2))*z

    def angular(r, time_like=False):
        return (acosh(r) - (1j*pi if time_like else 0.))/sqrt(1.-1./r**2)

    initial = angular((2*E**2-me**2)/me**2, True)
    final = angular((2*E**2-m**2)/m**2, True)
    same = angular((E**2-kz)/(me*m))
    opposite = angular((E**2+kz)/(me*m))
    return ref.e**2/(8*pi**2)*(qe**2*(initial-1) + q**2*(final-1) + 2*qe*q*(same-opposite))


def check_madloop(output, me):
    """Cross-check the three common top interferences after generating the table."""
    rows = list(csv.DictReader(StringIO(output)))
    count = 0
    with (here.parent/"ew-photonic-madloop"/"neutral_precision.csv").open() as source:
        for mg in csv.DictReader(source):
            if mg["channel"] != "et":
                continue
            values = [r for r in rows if r["field"] == "t" and float(r["me"]) == me
                      and float(r["energy"]) == float(mg["energy"])
                      and float(r["cosine"]) == float(mg["costheta"])]
            if not values:
                continue
            if len(values) != 16:
                raise ValueError("Missing top spin states")
            for key, quantity in (("ir_re", "single_pole"), ("photo_re", "finite")):
                result = sum(1.5*float(r["born"])*float(r[key]) for r in values)
                np.testing.assert_allclose(result, float(mg[quantity]), rtol=1.e-11, atol=0.)
            count += 1
    if count != 3:
        raise ValueError("Expected three common MadLoop points")


def generate(tensor, inputs, rows, writer):
    targets = dict(t=(inputs["Mtp"], 2/3, .5), b=(inputs["Mb"], -1/3, -.5), m=(inputs["Mm"], -1, -.5))
    writer.writerow("field,me,energy,cosine,h1,h2,h3,h4,born,uv_re,uv_im,ir_re,ir_im,photo_re,photo_im,total_re,total_im".split(","))
    for field, me, (energy, z) in product(targets, (inputs["Me"], 35.), [(400, -.64), (500, .3), (750, .79)]):
        beam, target = (me, -1., -.5), targets[field]
        trees = exchange(beam, target, energy, z)
        born = trees.sum(axis=0)
        box = boxes(tensor, beam, target, energy, z, False)
        rotated = boxes(tensor, beam, target, energy, z, True)
        np.testing.assert_allclose(box, rotated, rtol=1.e-9, atol=1.e-16)
        photo = box + sum(vertex(tensor, beam, target, energy, z, leg, trees) for leg in (0, 1))
        np.testing.assert_allclose(photo[1], soft_pole(beam, target, energy, z)*born, rtol=1.e-10, atol=1.e-23)
        print(field, me, energy, z, "photonic UV, IR, finite interference",
              (0.5 if field == "m" else 1.5)*np.einsum("ijkl,vijkl->v", born, photo.real))
        for idx in np.ndindex(born.shape):
            key = (field, me, energy, z, *(2*i-1 for i in idx))
            weak = rows.pop(key)
            np.testing.assert_allclose(born[idx], float(weak["born"]), rtol=1.e-10, atol=1.e-16)
            uv, ir, finite = photo[(slice(None), *idx)]
            uv += float(weak["weak_uv"])
            if abs(uv) > 1.e-14:
                raise ArithmeticError(f"Residual UV pole {uv} at {key}")
            total = finite + complex(float(weak["weak_re"]), float(weak["weak_im"]))
            writer.writerow([*key, born[idx], uv.real, uv.imag, ir.real, ir.imag,
                             finite.real, finite.imag, total.real, total.imag])
    if rows:
        raise ValueError("Unused weak reference data")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    table = here.parents[2]/"models"/"vars1.mdl"
    inputs = {k.strip(): float(x) for k, x, *_ in
              (line.split("|") for line in table.read_text().splitlines()[3:] if "|" in line)}
    ref.e, ref.sw, mw = inputs["EE"], inputs["SW"], inputs["MW"]
    ref.cw = sqrt(1-ref.sw**2)
    mz, ref.vev = mw/ref.cw, 2*ref.sw*mw/ref.e
    v.mass = dict(A=0., Z=mz, chi=mz, h=inputs["Mh"])
    with (here.parent/"ew-pair-weak-reference"/"reference.csv").open() as source:
        rows = {(r["field"], *(float(r[k]) for k in ("me", "energy", "cosine", "h1", "h2", "h3", "h4"))): r
                for r in csv.DictReader(source)}
    with StringIO() as out:
        generate(library(args.library, mz*mz), inputs, rows, csv.writer(out, lineterminator="\n"))
        check_madloop(out.getvalue(), inputs["Me"])
        args.csv.write_text(out.getvalue())
