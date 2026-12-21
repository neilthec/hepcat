#!/usr/bin/env python3
"""Independent on-shell Feynman numerator checks for five vanishing decays.

All components are polynomials over the Gaussian rationals. Overall
couplings, scalar denominators and polarization normalizations can be
stripped within each set of identical denominator products.
"""
from itertools import product
import numpy as np
from sympy import QQ_I
from sympy.polys.rings import ring

R, t, x, y, z, u, m, w, left, right = ring("t,x,y,z,u,m,w,a,b", QQ_I)
I = R(QQ_I(0, 1))


def vec(*v):
    return np.array([R(a) for a in v], dtype=object)


def dot(a, b):
    return 2*a[0]*b[0] - a @ b


def matrix(a):
    """Coefficients of the two-spinor matrix for a four-dimensional dyad."""
    e, px, py, pz = a[:4]
    return np.array([[e+pz, px-I*py], [px+I*py, e-pz]], dtype=object)


def adj(a):
    return np.array([[a[1, 1], -a[0, 1]], [-a[1, 0], a[0, 0]]], dtype=object)


def metric(n):
    return np.diag(vec(1, *([-1]*(n-1))))


def projector(p):
    # Unitary-gauge massive vector numerator, scaled by the mass squared.
    return metric(len(p))*w - np.outer(p, p)


def spin(a, side):
    return adj(a) if side else a


def closed(p, A, B, Z, side):
    """Three fermion links, both daughter vertices vectorial.

    Keep the two parent couplings separate. At each link the chirality
    either continues with a momentum or changes with a mass. Keep
    the two scalar entries independent. Physical masses correspond to
    (m,m). A formal (m+iu,m-iu) tests an orthogonal momentum pair.
    """
    mass = (left, right)

    def link(j, before, after):
        if before != after:
            return np.diag(vec(mass[before], mass[before]))
        return spin(matrix(p[j]), 1-before)

    a, b, c = map(matrix, (A, B, Z))
    result = R.zero
    for i, j in product(range(2), repeat=2):
        chain = (spin(c, side) @ link(0, side, i) @ spin(a, i) @ link(1, i, j)
                 @ spin(b, j) @ link(2, j, side))
        result += np.trace(chain)
    return result


def cubic(p, r, X):
    """W+, W-, neutral triple with all three momenta entering the vertex."""
    q = -p-r
    g = metric(len(p))
    return (g*dot(p-r, X) + np.outer(g @ (r-q), g @ X)
            + np.outer(g @ X, g @ (q-p)))


def quartic(X, Y):
    g = metric(len(X))
    return 2*g*dot(X, Y) - np.outer(g @ X, g @ Y) - np.outer(g @ Y, g @ X)


def w_triangle(p, A, B, Z):
    p0, p1, p2 = p
    return np.trace(cubic(p0, -p1, A) @ projector(p1) @ cubic(p1, -p2, B)
                    @ projector(p2) @ cubic(p2, -p0, Z) @ projector(p0))


def w_bubble(p, A, B, Z):
    p0, p1 = p
    return np.trace(cubic(p0, -p1, A) @ projector(p1) @ quartic(B, Z) @ projector(p0))


def turn(a):
    """Four quarter-turns of the loop alone. Each denominator is unchanged."""
    return (a + a.compose([(x, -y), (y, x)]) + a.compose([(x, -x), (y, -y)])
            + a.compose([(x, y), (y, -x)]))


def swapped(a):
    """A half-turn about x maps the reversed denominators to the first order."""
    return a.compose([(y, -y), (z, -z)])


def denominators(p):
    return tuple(dot(a, a)-w for a in p)


def test(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def z_tests(n):
    # Scale all momenta by MZ/2. Every internal mass is symbolic.
    # In a single W trace all directions orthogonal to the physical
    # components and the loop give identical independent contributions.
    def v(a, b, c, d, extra=0):
        return vec(a, b, c, d, extra, *([0]*(n-5)))

    k, l = v(1, 0, 0, 1), v(1, 0, 0, -1)
    loop = v(t, x, y, z, u)
    first = (loop, loop-k, loop-k-l)
    second = (loop, loop-l, loop-l-k)
    for p, q in zip(denominators(first), denominators(second)):
        test(p == swapped(q) and turn(p) == 4*p, "changed a scalar denominator")
    helicities = (-1, 1)
    raw, partial = {}, {}
    for h, i, j in product((-1, 0, 1), helicities, helicities):
        A, B = v(0, 1, -I*i, 0), v(0, -1, -I*j, 0)
        Z = v(0, 1, I*h, 0) if h else v(0, 0, 0, 1)
        test(not (dot(k, A) or dot(l, B) or dot(k+l, Z)), "polarization")
        terms = {
            "W triangle": (w_triangle(first, A, B, Z), w_triangle(second, B, A, Z)),
            "AZ contacts": (w_bubble(first[:2], A, B, Z), w_bubble(second[:2], B, A, Z)),
        }
        if n == 5:
            for side in range(2):
                terms["fermion "+"LR"[side]] = (closed(first, A, B, Z, side),
                                                 closed(second, B, A, Z, side))
        # The AA contact is symmetric by itself. Use the same change
        # of variable on that single integral, without doubling its weight.
        contact = w_bubble(first[::2], Z, A, B)
        terms["AA contact"] = (contact, contact)
        for label, (a, b) in terms.items():
            raw[label] = raw.get(label, 0)+int(bool(a or b))
            pa, pb = turn(a), swapped(turn(b))
            partial[label] = partial.get(label, 0)+int(bool(pa or pb))
            test(not (pa+pb), f"failed {label}, {h,i,j}, dimension {n}")
    print(n, "directions. Nonzero before rotation", raw)
    print("Nonzero before adding the reversed order", partial)
    test(all(a == 12 for a in raw.values()), "lost a nonzero raw numerator")
    test(all(a == 2 for a in partial.values()), "lost an orientation cancellation")


def h_tests():
    # Scale all momenta by Mh/2. The open spinor projection is the
    # (down,up) entry for nu(-) and antinu(+). The other external slots
    # have no left spinor and vanish before the loop contraction.
    p, q = vec(1, 0, 0, 1), vec(1, 0, 0, -1)
    k = vec(t, x, y, z)
    g = metric(4)
    basis = list(map(matrix, np.identity(4, dtype=int)))

    def ends(P, link):
        # Retain each spinor matrix and contract both vector ends first.
        return sum((L @ link @ U)*P[i, j]
                   for i, L in enumerate(basis) for j, U in enumerate(basis))

    # Two W links and one charged lepton, or two Z links and a neutrino.
    # Both chiral end vertices select the momentum term.
    a, b = k-p, k+q
    vv = ends(projector(a) @ g @ projector(b), adj(matrix(k)))
    # The charged lepton Yukawa interaction joins the two chiralities.
    # Exactly one of the two adjoining fermion momenta is replaced by m.
    ff = ends(projector(k), (adj(matrix(p-k))+adj(matrix(-q-k)))*m)
    down, up = vec(0, 1), vec(1, 0)
    rotation = np.diag(vec(-I, I))
    for chain in (vv, ff):
        # Half-turn of the transverse loop coordinates. Check covariance
        # of the entire open product, including the diagonal entries.
        rotated = rotation @ chain @ adj(rotation)
        for entry, other in zip(chain.flat, rotated.flat):
            test(entry.compose([(x, -x), (y, -y)]) == other, "open spinor rotation")
        test(down @ chain @ up, "missing raw scalar numerator")
        for nu, anti in product((down, 0*up), (0*down, up)):
            test(not turn(nu @ chain @ anti), "nonvanishing scalar vertex")
    for d in denominators((a, b, k)):
        test(turn(d) == 4*d, "changed a scalar denominator")
    test(not matrix(p+q)[1, 0], "nonzero h-Z mixing projection")
    print("h -> neutrinos. Nonzero monomials before rotation", len(vv[1, 0]), len(ff[1, 0]))


def color():
    # Strip the generator normalization. Use the unnormalized eighth
    # generator so every entry lies in the Gaussian rationals.
    generators = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for a in (R.one, I):
            g = np.full((3, 3), R.zero, dtype=object)
            g[i, j], g[j, i] = a, -a if a == I else a
            generators.append(g)
    generators.extend([np.diag(vec(1, -1, 0)), np.diag(vec(1, 1, -2))])
    for i, a in enumerate(generators):
        for j, b in enumerate(generators):
            expected = (6 if i == 7 else 2) if i == j else 0
            test(np.trace(a @ b) == np.trace(b @ a) == R(expected), f"color trace {i,j} = {np.trace(a@b)}")


if __name__ == "__main__":
    color()
    h_tests()
    for d in (5, 6):
        z_tests(d)
