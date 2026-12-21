#!/usr/bin/env python3
"""Independent Feynman contractions for neutral threshold projections."""
from itertools import product
import csv
import sys
from pathlib import Path

import numpy as np
import mpmath as mp

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent/"neutral-decay-zero-reference"))
sys.path.insert(0, str(here.parent/"ew-reference"))
from zeros import (R, I, t, x, y, z, u, m, w, left, right, vec, dot, matrix,
                   adj, metric, projector, cubic, quartic, spin, color, test)
from reference import Bosons, Terms


def fermion(links, C, A, B, kind):
    """Close an electromagnetic end, then the two neutral ends."""
    masses = (m+I*u, m-I*u)
    couplings = (left+right, left-right) if kind == "Z" else (R.one, R.one)
    scalar = int(kind == "h")
    ident = np.diag(vec(1, 1))
    vertices = [tuple(spin(matrix(a), side) for side in (0, 1)) for a in (C, A, B)]
    momenta = [tuple(spin(matrix(k), 1-side) for side in (0, 1)) for k in links]

    def link(j, before, after):
        if before != after:
            return ident*masses[before]
        return momenta[j][before]

    total = R.zero
    for a, b, c in product((0, 1), repeat=3):
        if kind == "axial" and b != c:
            continue
        L = ident if scalar else vertices[1][b]
        H = ident if scalar else vertices[2][c]
        chain = (vertices[0][a] @ link(0, a, b) @ L @ link(1, b^scalar, c)
                 @ H @ link(2, c^scalar, a))
        weight = (-1)**b if kind == "axial" else couplings[b]*couplings[c]
        total += weight*np.trace(chain)
    return total


def reverse(p):
    return tuple(-k for k in reversed(p))


def vectors(links, C, A, B, kind):
    """Charged W triangle and contact bubbles with arbitrary loop momentum."""
    h = kind == "h"
    p, q, r = links
    U, V, W = map(projector, links)
    g = metric(len(p))
    neutral = cubic(r, -p, C)
    first = g if h else cubic(p, -q, A)
    second = g if h else cubic(q, -r, B)
    triangle = np.trace(neutral @ U @ first @ V @ second @ W)
    bubble = np.trace(neutral @ U @ (g if h else quartic(A, B)) @ W)
    other = R.zero if h else np.trace(first @ V @ quartic(B, C) @ U)
    return triangle, bubble, other


def reversal():
    color()
    for dim in (5, 6):
        def v(a, b, c, d, extra=0):
            return vec(a, b, c, d, extra, *([0]*(dim-5)))

        k = v(t, x, y, z, u)
        # Generic external routings and spinor dyads. These cancellations
        # do not require vanishing external virtualities.
        p, q = v(1, 2, 1, -1), v(2, 0, -1, 3)
        A, B, C = v(1, 3, 2, 1), v(-1, 2, -2, 0), v(2, 1, -1, 1)
        links = k, k-p, k-p-q
        rev = reverse(links)
        test([dot(a,a) for a in links] == [dot(b,b) for b in rev[::-1]], "routing")
        for kind in ("A", "h", "Z"):
            if dim == 5:
                first = fermion(links, C, A, B, kind)
                second = fermion(rev, C, B, A, kind).compose(u, -u)
                total = first + second
                even = total + total.compose(u, -u)
                test(first and second, "missing charged fermion products")
                if kind == "Z":
                    test(even and all(k[-2:] == (1,1) for k in even),
                         "wrong charge conjugation in the ZZ trace")
                else:
                    test(not even, "fermion reversal "+kind)
        # Prove reversal locally as polynomial identities, then check
        # the complete trace at nonzero integer momenta.
        for i, X in enumerate((A, B, C)):
            j = (i+1) % 3
            test(np.array_equal(projector(links[i]), projector(-links[i]).T),
                 "W spin product")
            test(np.array_equal(cubic(links[i], -links[j], X),
                                -cubic(-links[j], links[i], X).T), "cubic")
            test(np.array_equal(quartic(X,A), quartic(A,X).T), "quartic")
        point = v(8,1,3,-2,4)
        probe = point, point-p, point-p-q
        for kind in ("A", "h", "Z"):
            a, b, c = vectors(probe, C, A, B, kind)
            ra, rb, _ = vectors(reverse(probe), C, B, A, kind)
            test(a and b and not (a+ra or b+rb), "vector reversal "+kind)
            if kind != "h":
                _, _, rc = vectors((-probe[1], -probe[0], -probe[2]), C, A, B, kind)
                test(c and not (c+rc), "contact reversal "+kind)
    print("AAA, AGG, Ahh, AZZ. Reversed matter and W traces and contacts passed")


def axial():
    # In units M_Z=1, K=p+r. The real decay has no phase space.
    # Use complex on-shell momenta over the Gaussian rationals.
    p, r = vec(1, 1, I, 0), vec(-1, 1, I, 0)
    K = p+r
    test(dot(p,p) == dot(r,r) == R.one and not dot(K,K), "mass shells")
    A = [vec(1,1,0,0), vec(I,0,1,0), vec(0,0,0,1)]
    B = [vec(-1,1,0,0), vec(-I,0,1,0), vec(0,0,0,1)]
    C = [vec(1,0,0,-1), vec(1,0,0,1)]
    # The two Zs have equal couplings. Select vector times axial by
    # taking the difference between purely left and purely right.
    nonzero = [0, 0]
    for a, b, c in product(A, B, C+[K]):
        test(not (dot(p,a) or dot(r,b) or dot(K,c)), "spin bases")
        def trace(p, a, b):
            k = vec(t,x,y,z) + p*left + K*right
            return fermion((k, k-p, k-K), c, a, b, "axial")
        total = trace(p, a, b) + trace(r, b, a)
        base = total.compose([(s, R.zero) for s in (t,x,y,z,u)])
        coeff = sum((-1 if j else 1)*total.diff(s).diff(s)
                    for j,s in enumerate((t,x,y,z)))
        extra = total.diff(u).diff(u)
        # After radial integration and expansion through finite order,
        # the integrand is logpart*(UV - log(delta)) + rest/delta.
        # The D-4 angular part supplies the rational term 2*extra.
        delta = m*m-left*(1-left)
        logpart = (1-left)*coeff
        rest = (1-left)*(2*extra*delta-4*base)
        test(not (base.diff(right) or coeff.diff(right) or extra.diff(right)),
             "second parameter dependence")
        if coeff:
            nonzero[int(c is K)] += 1
        # Verify the complete antiderivative as polynomial identities
        # before integrating through the massive timelike cut.
        weight = logpart.compose(left, R.zero)
        primitive = weight*left*(1-left)**2
        test(logpart == primitive.diff(left), "axial pole and log")
        test(not (rest+primitive*delta.diff(left)), "axial finite and rational")
        test(not (primitive.compose(left,R.zero) or primitive.compose(left,R.one)),
             "axial endpoint")
    test(nonzero == [4, 4], "missing intermediate axial terms")
    print("AZZ. All 18 physical spin slots and 9 Ward replacements passed")


def angular():
    # Check the two elementary angular contractions in four dimensions.
    # Their D extension follows from the dot product trace and isotropy.
    g = (1,-1,-1,-1)
    basis = [matrix(vec(*v)) for v in np.identity(4, dtype=int)]
    for A in basis:
        result = sum(s*(K @ adj(A) @ K) for s, K in zip(g, basis))
        test(np.array_equal(result, -2*A), "angular spin trace")
    # Exact D-dimensional integration by parts with I, J and B arbitrary
    # vacuum integrals. Multiply the vertex by 2*D*W to clear denominators.
    D, L, W, I11, J12, BW = t, x, y, z, m, w
    twice_J21 = D*I11-2*J12
    twice_LI21 = twice_J21-2*I11
    LI12 = J12-BW
    twice_DT = (2-D)*twice_J21+D*twice_LI21
    total = ((W*(D-2)+L)*twice_DT + 4*L*J12 + 8*(D-1)*W*J12
             -4*D*W*LI12)
    test(total == 4*D*W*BW, "proper charge projection")
    # Charged matter in AZ mixing at zero momentum. A=(L B)/(D/2-1).
    test(not ((2-D)*(2+(D-2))+D*(D-2)), "fermion AZ mixing")


def weight(value, constant, slope):
    """Apply c(4-2 epsilon) = constant + slope * epsilon to a UV integral."""
    return value*constant + Terms(finite=slope*value.uv)


def proper(L, W, scale):
    def delta(t):
        return t*L+(1-t)*W

    def log(t):
        return mp.log(scale**2/delta(t))

    # Independent quadrature, resolving even the electron endpoint.
    borders = [0, 1-mp.sqrt(L/W), 1-L/W, 1]
    def integrate(fun):
        return mp.quad(fun, borders)

    I21 = Terms(finite=-integrate(lambda t: t/delta(t)))
    I12 = Terms(finite=-integrate(lambda t: (1-t)/delta(t)))
    J21 = Terms(1, 0, integrate(lambda t: 2*t*(log(t)-mp.mpf(".5"))))
    J12 = Terms(1, 0, integrate(lambda t: 2*(1-t)*(log(t)-mp.mpf(".5"))))
    T = weight(J21, -.5, .25)+I21*L
    # Photon on lepton, photon on bosons, then the two mixed orders.
    return [weight(T, 2, -2), T*(L/W),
            weight(J12, 3, -.5), weight(J12, .5, .25)*(L/W),
            I12*(-L), I12*(-L)]


def neutrinos(output):
    mp.mp.dps = 48
    model = (here.parents[2]/"models/vars1.mdl").read_text()
    p = {k.strip(): mp.mpf(v) for k, v, *_ in
         (row.split("|") for row in model.splitlines()[3:] if "|" in row)}
    e, sw, mw, mh = (p[k] for k in ("EE", "SW", "MW", "Mh"))
    cw = mp.sqrt(1-sw**2)
    mz = mw/cw
    factor = e**3/(32*mp.pi**2*sw**2)
    gnu = e/(2*sw*cw)
    worst, rows = 0, []
    for mu in (mz, 2*mz):
        # Evaluate the mixed two-point reference independently of the
        # proper-vertex integrals, in the same linear Feynman gauge.
        gauge = Bosons(mz, mw, mh, 4*mp.pi/e**2, mu)
        mix = gauge.sigma("AZ", 0)*(gnu/mz**2)
        for flavor, mass in (("ne","Me"), ("nm","Mm"), ("nl","Ml")):
            pieces = [v*factor for v in proper(p[mass]**2, mw**2, mu)]
            vertex = sum(pieces)
            total = vertex+mix
            err = max(abs(total.uv), abs(total.ir), abs(total.finite))/abs(mix.uv)
            test(err < mp.mpf("1e-35"), "charge cancellation "+flavor)
            test(all(a.finite for a in pieces) and mix.finite, "inactive charge product")
            worst = max(worst, err)
            for name, item in zip(("Wll","phill","lWW","lphiphi","lWphi","lphiW",
                                   "proper","mixing","total"), [*pieces, vertex, mix, total]):
                rows.append([flavor, p[mass], mu, name, item.uv, item.finite])
    if output:
        with output.open("w") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow("field partner_mass mu part uv finite".split())
            for row in rows:
                writer.writerow(v if isinstance(v, str) else mp.nstr(v, 20) for v in row)
    print("ne, nm, nl. Maximum UV or finite remainder / |mixing pole|",
          mp.nstr(worst, 6))

if __name__ == "__main__":
    reversal()
    axial()
    angular()
    neutrinos(Path(sys.argv[1]) if len(sys.argv)>1 else None)
