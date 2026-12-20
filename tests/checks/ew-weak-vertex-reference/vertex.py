#!/usr/bin/env python3
"""Independent weak vertex reference for two internal fermions."""
import argparse
import csv
from io import StringIO
from itertools import product
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np

# Only the independent box reference supplies spinors, interactions and
# Cartesian moment integrals. No HEPCAT amplitudes or code are loaded.
sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "ew-weak-lower-reference"))
from lower import ref, tensors


def act(name, n, species, states):
    m, q, t = species
    return ref.vertex(name, n, m, m, q, t)(*states)


def line(leg, species, energy, z):
    m, _, _ = species
    u, v = ref.external(energy/2, m, z)
    k = sqrt(energy**2/4-m*m)
    p = np.array([energy/2, k*sqrt(1-z*z), 0., k*z])
    q = p.copy()
    q[0] *= -1
    if leg == 0:
        return (v, q), (u, p)
    return (u, p), (v, q)


def exchange(internal, spectator, states, s, leg):
    """Central insertion between the two internal spinors, other pair explicit."""
    (row, _), (col, _) = states
    for name in ("A", "Z", "h", "chi"):
        for n, weight in ref.polarizations(name):
            current = ref.paired(row, act(name, n, spectator, col))
            if n == 0:
                # The two helicity eigenvectors on this line are orthogonal.
                # Evaluate the temporal and scalar components without
                # cancellation from rotating the spinors into the plane.
                m, _, t = spectator
                if name == "A":
                    stable = 0.
                elif name == "Z":
                    stable = m*ref.e*t/(ref.sw*ref.cw)
                elif name == "chi":
                    stable = (-1 if leg == 0 else 1)*sqrt(s)*2j*t*m/ref.vev
                else:
                    stable = np.diag(current)
                stable = stable*np.eye(2)
                np.testing.assert_allclose(current, stable, atol=2.e-13, rtol=1.e-13)
                current = stable
            # Feynman-gauge projection uses a separate neutral Goldstone.
            # The full calculation replaces it by the temporal part of
            # the longitudinal product on the central exchange.
            factor = weight*current/(s-mass[name]**2)
            difference = -1 if name == "chi" else -s/mass["Z"]**2 if name == "Z" and n == 0 else 0
            vertex = ref.vertex(name, n, internal[0], *internal)
            yield vertex, factor, difference


def numerator(x, m):
    """Act on two chiral spinors with 1,r0,r1,r2,r3 as the basis."""
    l, r = x[:, 0], x[:, 1]
    y = np.empty((5, *x.shape), complex)
    y[0, :, 0] = m*r
    y[0, :, 1] = m*l
    for j, (g, sigma) in enumerate(zip(ref.metric, ref.sigma), 1):
        y[j, :, 0] = g*sigma @ l
        y[j, :, 1] = sigma @ r
    return y


def endpoint(name, n, external, internal, state):
    """Divide the quadratic endpoint numerator by the adjacent denominator."""
    m, charge, t3 = external
    u, p = state
    f = internal[0]
    x = np.zeros((5, 2, 2, 2), complex)
    if n == "k":
        # k=p-r. Compute the p action independently from the external
        # equation to protect tiny helicity components at the beam mass.
        for j in range(4):
            a = np.array(ref.vertex(name, j, f, m, charge, t3)(*u))
            x[0] += p[j]*a
            x[1+j] = -a
        stable = m*np.array(ref.vertex(name, 0, f, m, charge, t3)(*u[::-1]))
        np.testing.assert_allclose(x[0], stable, atol=1.e-13*abs(p[0])*np.max(abs(x[1:])), rtol=0.)
        x[0] = stable
    else:
        x[0] = ref.vertex(name, n, f, m, charge, t3)(*u)

    # The r0^2 coefficient determines the quotient. Check all sixteen
    # degree-two coefficients of the symmetrized polynomial independently.
    poly = numerator(x, f)
    quotient = poly[1, 1].copy()
    quadratic = poly[1:, 1:]
    expected = np.einsum('ab,ijk->abijk', np.diag(ref.metric), quotient)
    np.testing.assert_allclose((quadratic + quadratic.swapaxes(0, 1))/2, expected,
                               atol=1.e-13*np.max(abs(poly)))
    h = poly[:, 0].copy()
    h[1:] += poly[0, 1:]
    h[0] += f*f*quotient

    if n == "k":
        # Compare with the independent scalar vertex in Feynman gauge.
        partner = "phi" if name == "W" else "chi"
        factor = (-2*t3 if name == "W" else 1j)*mass[name]
        phi = np.zeros_like(x)
        phi[0] = ref.vertex(partner, 0, f, m, charge, internal[2])(*u)
        np.testing.assert_allclose(h, factor*numerator(phi, f)[:, 0],
                                   rtol=1.e-12, atol=1.e-13*np.max(abs(poly)))

    # Translate from r to the common loop momentum k=p-r.
    h[0] += np.einsum("j,jabc->abc", p, h[1:])
    h[1:] *= -1
    return h, quotient


def raw_ends(k, name, n, external, internal, point):
    """Insert the complete momentum at an endpoint before any reduction."""
    m, charge, t = external
    u, p = point
    f = internal[0]
    if n == "k":
        x = sum(c*np.array(ref.vertex(name, j, f, m, charge, t)(*u))
                for j, c in enumerate(k))
    else:
        x = ref.vertex(name, n, f, m, charge, t)(*u)
    r = p-k
    return np.array([np.tensordot(ref.metric*r, ref.sigma, axes=1) @ x[0]+f*x[1],
                     np.tensordot(r, ref.sigma, axes=1) @ x[1]+f*x[0]])


def contracted(left, right, exchange):
    """Return the two central-exchange prescriptions for arbitrary line ends."""
    projected = np.zeros((*left.shape[:-3], *right.shape[:-3], 2, 2, 2, 2), complex)
    difference = np.zeros_like(projected)
    for vertex, weight, sign in exchange:
        col = np.stack(vertex(right[..., 0, :, :], right[..., 1, :, :]), axis=-3)
        # Contract both internal spin indices and retain both helicities.
        joined = np.tensordot(left.conj(), col, axes=([-3, -2], [-3, -2]))
        joined = np.moveaxis(joined, left.ndim-3, -2)
        value = joined[..., None, None]*weight
        projected += value
        if sign:
            difference += sign*value
    return projected, difference


def divide_center(delta, p, q, m, f):
    """Divide the central difference by the two fermion denominators."""
    # dL*(A+B.k) + dR*(C-B.k). The cubic terms cancel. In the pair rest
    # frame dL-dR=-4*p0*k0. Spatial squares give A+C, the k0 coefficient
    # gives A-C, and the k0*kj coefficients give B.
    total = -delta[2, 2]
    diff = -(delta[1, 0]+delta[0, 1])/(2*p[0])
    a, b = np.zeros_like(delta[0]), np.zeros_like(delta[0])
    a[0], b[0] = (total+diff)/2, (total-diff)/2
    a[1] = (total-delta[1, 1])/(4*p[0])
    a[2:] = -(delta[1, 2:]+delta[2:, 1])/(4*p[0])
    b[1:] = -a[1:]
    check = delta.copy()
    for factor, v in ((a, p), (b, q)):
        check[:, 0] -= (m*m-f*f)*factor
        for i, norm in enumerate(ref.metric, 1):
            check[i, i] -= norm*factor[0]
            check[i, :] += 2*norm*v[i-1]*factor
    norm = np.max(abs(delta))
    residual = np.max(abs(check+check.swapaxes(0, 1)))
    if residual > max(1.e-20, 1.e-11*norm):
        raise ArithmeticError(f"Central polynomial residual {residual}, norm {norm}")
    return a, b


def calculate(tensor, leg, sector, field, me, energy, z):
    species = dict(t=(inputs["Mtp"], 2/3, .5), b=(inputs["Mb"], -1/3, -.5),
                   m=(inputs["Mm"], -1, -.5), e=(me, -1., -.5), nu=(0., 0., .5))
    pair = ["e", field]
    charged = sector == "charged"
    outer = pair[leg]
    partner = dict(e="nu", m="nu", t="b", b="t")[outer] if charged else outer
    ext, internal = species[outer], species[partner]
    other = species[pair[1-leg]]
    m, f, s = ext[0], internal[0], energy**2
    left, right = line(leg, ext, energy, z if leg else 1)
    p, q = left[1], right[1]
    spectator = line(1-leg, other, energy, 1 if leg else z)
    exchange_terms = list(exchange(internal, other, spectator, s, 1-leg))
    # The first axis runs over the projection and the full correction,
    # the second over the real UV residue and complex finite part.
    result = np.zeros((2,)*6, complex)
    for name in (["W"] if charged else ["Z", "h"]):
        M = mass[name]
        triangle = tensor([-p, -q], [m*m, s, m*m], [M, f, f])
        lp = tensor([-p], [m*m], [M, f])
        rq = tensor([-q], [m*m], [M, f])
        tadpole = M*M*np.array([1., 1.+np.log(mass["Z"]**2/(M*M))])
        modes = [(0, -1.)] if name == "h" else [*enumerate(ref.metric), ("k", -1./M**2)]
        for n, weight in modes:
            hl, al = endpoint(name, n, ext, internal, left)
            hr, ar = endpoint(name, n, ext, internal, right)
            h, delta = contracted(hl, hr, exchange_terms)
            a, b = divide_center(delta, p, q, m, f)
            correction = (np.einsum("vi,iabcd->vabcd", rq[:, 0], a)
                          + np.einsum("vi,iabcd->vabcd", lp[:, 0], b))
            raw_delta = np.einsum("vij,ijabcd->vabcd", triangle, delta)
            raw_delta[1] -= (a[0]+b[0])/2
            bound = np.einsum("vij,ijabcd->vabcd", abs(triangle), abs(delta))
            np.testing.assert_allclose(raw_delta, correction, rtol=2.e-11,
                                       atol=1.e-13*np.max(bound))
            projected = np.einsum("vij,ijabcd->vabcd", triangle, h)
            full = projected + correction
            if n == "k":
                # The one- and two-denominator cancellations keep the raw
                # central exchange. There is no second central reduction.
                single_l = sum(contracted(al, hr, exchange_terms))
                single_r = sum(contracted(hl, ar, exchange_terms))
                both = sum(contracted(al, ar, exchange_terms))
                full += np.einsum("vi,iabcd->vabcd", rq[:, 0], single_l)
                full += np.einsum("vi,iabcd->vabcd", lp[:, 0], single_r)
                full += np.einsum("v,abcd->vabcd", tadpole, both)
            # At two arbitrary loop momenta compare the polynomial
            # decomposition to an unreduced evaluation, denominator free.
            for k in (np.array([7., 39., -21., 126.]), np.array([-93., -87., 5., 22.])):
                u = np.r_[1., k]
                dl, dr = ((v-k) @ (ref.metric*(v-k))-f*f for v in (p, q))
                l = raw_ends(k, name, n, ext, internal, left)
                r = raw_ends(k, name, n, ext, internal, right)
                raw = sum(contracted(l, r, exchange_terms))
                reduced = np.einsum("i,j,ijabcd->abcd", u, u, h)
                reduced += np.einsum("i,iabcd->abcd", u, dl*a+dr*b)
                if n == "k":
                    reduced += np.einsum("i,iabcd->abcd", u, dl*single_l+dr*single_r)
                    reduced += dl*dr*both
                np.testing.assert_allclose(raw, reduced, rtol=1.e-12, atol=1.e-13*np.max(abs(raw)))
            result += weight*np.array([projected, full])
    # Convert left and right helicities into physical fermion order.
    if leg == 0:
        result = result.transpose(0, 1, 3, 2, 4, 5)
    else:
        result = result.transpose(0, 1, 5, 4, 2, 3)
    return result/(16*pi*pi)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("csv", type=Path)
    opts = parser.parse_args()
    table = here.parents[2]/"models"/"vars1.mdl"
    inputs = {k.strip(): float(v) for k, v, *_ in
              (line.split("|") for line in table.read_text().splitlines()[3:] if "|" in line)}
    ref.e, ref.sw, mw = inputs["EE"], inputs["SW"], inputs["MW"]
    ref.cw = sqrt(1-ref.sw**2)
    mz, ref.vev = mw/ref.cw, 2*ref.sw*mw/ref.e
    mass = dict(A=0., Z=mz, h=inputs["Mh"], W=mw, chi=mz, phi=mw)
    tensor = tensors(opts.library, mz*mz)
    points = [(400, -.64), (500, .3), (750, .79)]
    keys = ["sector", "field", "me", "energy", "cosine", "h1", "h2", "h3", "h4"]
    components = [leg+"_"+part+"_"+c for leg in ("incident", "outgoing")
                  for part in ("projected", "full") for c in ("uv", "re", "im")]
    with StringIO() as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(keys + components)
        for sector, field, me, (energy, z) in product(("neutral", "charged"), ("t", "b", "m"),
                                                      (inputs["Me"], 35.), points):
            data = np.array([calculate(tensor, leg, sector, field, me, energy, z) for leg in range(2)])
            np.testing.assert_allclose(data[:, :, 0].imag, 0., atol=1.e-16)
            for idx in np.ndindex((2,)*4):
                row = [sector, field, me, energy, z, *(2*i-1 for i in idx)]
                for leg, part in product(range(2), repeat=2):
                    uv, finite = data[(leg, part, slice(None), *idx)]
                    row.extend([uv.real, finite.real, finite.imag])
                writer.writerow(row)
        opts.csv.write_text(out.getvalue())
