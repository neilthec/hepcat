#!/usr/bin/env python3
"""Feynman validation only. Closed-fermion virtual corrections to e E -> W- W+."""
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product
from math import sqrt, pi
from pathlib import Path
import sys

import numpy as np
from mpmath import mp


here = Path(__file__).resolve().parent
mp.dps = 50
table = here.parents[2]/"models/vars1.mdl"
inputs = {k.strip(): mp.mpf(x) for k, x, *_ in
          (line.split("|") for line in table.read_text().splitlines()[3:] if "|" in line)}
e, sw, mw, mh = [float(inputs[k]) for k in ("EE", "SW", "MW", "Mh")]
cw = sqrt(1-sw*sw)
g = e/sw
vev = 2*mw/g
w, z, h = mw**2, (mw/cw)**2, mh**2
C = 1/(16*pi*pi)
helicities = tuple(product((-1, 1), (-1, 1), (-2, 0, 2), (-2, 0, 2)))


def families(me):
    for up, down in (("Mu", "Md"), ("Mc", "Ms"), ("Mtp", "Mb")):
        yield inputs[up], inputs[down], 3
    for mass in (me, inputs['Mm'], inputs['Ml']):
        yield mp.mpf(0), mass, 1


@lru_cache(None)
def charged(a, b, p, mu2):
    """Real on-shell W self-energy integral and its principal-value slope."""
    center = (p+a-b)/(2*p)
    radius = mp.sqrt(center**2-a/p)
    r, t = center-radius, center+radius
    cuts = sorted([0, 1]+[x for x in (r, t) if not x.imag and 0 < x < 1])

    def integrand(x):
        X = x*(1-x)
        u = a*(1-x) + b*x
        if u == p*X:
            return 0
        # Pack the real mass derivative's logarithm in the imaginary slot.
        return (2*p*X-u + 2j*X)*mp.log(mu2/abs(u-p*X))

    v = mp.quad(integrand, cuts)
    # The non-logarithmic derivative is -X + X^2/((x-r)(x-t)).
    # Integrate the polynomial and the two simple poles separately.
    def pole(x, y):
        return (x*(1-x))**2/(x-y)*mp.log(abs((1-x)/x)) if x else 0
    slope = v.imag+mp.mpf(1)/6+(r+t-2)/2+(r+t-1)**2-r*t+pole(r, t)+pole(t, r)
    return v.real, slope.real


@lru_cache(None)
def insertions(me, s, uv, bare):
    """Use on-shell subtractions in the Thomson scheme and real external shifts."""
    W = inputs["MW"]**2
    H = inputs["Mh"]**2
    sine = inputs["SW"]
    cos = mp.sqrt(1-sine**2)
    Z = W/cos**2
    K = 1/(16*mp.pi**2)
    F = inputs['EE']**2
    de = dw = dz = dh = wave = 0
    aa = az = zz = scalar = 0
    for up, down, n in families(me):
        a, b = up**2, down**2
        mass, slope = (W/3-(a+b)/2, mp.mpf(1)/3) if uv else charged(a, b, W, Z)
        dw += K*F*n/sine**2*mass
        wave -= K*F*n/sine**2*slope
        for a, t in ((up**2, mp.mpf('.5')), (down**2, mp.mpf('-.5'))):
            q = t + (mp.mpf(1)/6 if n == 3 else -mp.mpf('.5'))
            gv = (t/2-q*sine**2)/(sine*cos)
            ga = t/(2*sine*cos)
            y = K*n*a*F/(4*W*sine**2)
            B = 1 if uv else mp.log(Z/a) if a else 0

            def bubble(p):
                if uv:
                    return 1
                if not a:
                    return 2+mp.log(Z/p)+1j*mp.pi
                beta = mp.sqrt(1-4*a/p)
                if beta.imag:
                    return 2+B-2*beta.imag*mp.atan(1/beta.imag)
                return 2+B-beta*(2*mp.atanh(beta)-1j*mp.pi)

            def vv(p):
                return n*F*K*4/3*((p+2*a)*bubble(p)-2*a*B-(0 if uv else p/3))

            def weak(p):
                return (gv**2+ga**2)*vv(p)-2*y*Z*bubble(p)

            def higgs(p):
                return -2*y*(2*a*(B+int(not uv))+(4*a-p)*bubble(p))

            de += 2*K*n*F*q*q*B/3
            dz += weak(Z).real
            dh += higgs(H).real
            zz += weak(s)
            aa += q*q*vv(s)
            az += q*gv*vv(s)
            scalar += higgs(s)

    ds = -(cos/sine)**2*(dw/W-dz/Z)/2
    if bare:
        de = ds = wave = dz = dh = 0
    return np.array([de, ds, wave, aa, az, zz-dz, scalar-dh], dtype=complex)


def load(path):
    lib = ct.CDLL(str(Path(path).resolve()))
    lib.start.argtypes = [ct.c_double]
    lib.start.restype = ct.c_int
    bits = lib.start(z)
    if bits != 113:
        raise ArithmeticError(f"Expected binary128, got {bits} bits")
    arr = np.ctypeslib.ndpointer(float, flags="C_CONTIGUOUS")
    lib.triangle.argtypes = [arr, arr, arr,
                             np.ctypeslib.ndpointer(complex, shape=(2, 5, 5, 5), flags="C_CONTIGUOUS")]
    lib.triangle.restype = ct.c_int
    return lib


# The two-spinor matrix for a polarization and the adjugate for momentum.
sigma = np.array([np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
metric = np.array([1, -1, -1, -1])
adj = metric[:, None, None]*sigma


def dot(a, b):
    return (metric*a) @ b


def matrix(a, basis=sigma):
    return np.einsum("m,mij->ij", a, basis)


def spinors(E, me, particle, anti):
    big = sqrt(E+sqrt(E*E-me*me))
    small = me/big
    up, down = np.eye(2)
    u = (big*down, small*down) if particle < 0 else (small*up, big*up)
    v = (small*down, -big*down) if anti < 0 else (big*up, -small*up)
    return u, v


def WW(E, k, cosine, h3, h4):
    sine = sqrt(1-cosine**2)
    def vector(sign, spin):
        if not spin:
            return np.array([k, sign*E*sine, 0, sign*E*cosine])/mw
        return np.array([0, sign*cosine, -1j*(spin/2), -sign*sine])/sqrt(2)
    return vector(1, h3), vector(-1, h4)


def triangles(lib, me, s, p3, p4):
    """Integrate products in the order neutral, last W, first W."""
    P = p3+p4
    momenta = np.array([w, w, s], float)
    terms = []
    for U, D, colors in families(me):
        for m, partner, isospin, first in ((D, U, -.5, p3), (U, D, .5, p4)):
            q = isospin+(1/6 if colors == 3 else -.5)
            m = float(m)
            couplings = [e*q, g/cw*(isospin-q*sw*sw), -g/cw*q*sw*sw, m/vev]
            A = np.empty((2, 5, 5, 5), complex)
            rc = lib.triangle(np.array([-first, -P], float), momenta,
                              np.array([m*m, partner**2, m*m], float), A)
            if rc or not np.isfinite(A).all():
                raise ArithmeticError(f"COLLIER triangle error {rc}")
            # Each metric pair of loop momenta multiplies the trace by
            # (2-D)/(-2). Its evanescent part shifts the finite coefficient
            # by minus the pole. Terms of degree <= 1 are UV convergent.
            A[1] -= A[0]
            terms.append((isospin, m, couplings, colors*C*g*g/2*A))
    return terms


def vertex(terms, p3, p4, em, ep):
    """Fermion triangles for fixed W polarizations. Return UV and finite terms."""
    V = np.zeros((2, 2, 4), complex)
    S = np.zeros((2, 2), complex)
    P = p3+p4
    last = np.stack([-matrix(P, adj), *adj])
    zero = np.stack([np.zeros((2, 2)), *adj])
    for iso, m, (charge, zl, zr, yukawa), A in terms:
        p, x, y = (p3, em, ep) if iso < 0 else (p4, ep, em)
        middle = np.stack([-matrix(p, adj), *adj])
        # Fixed chirality at the two W insertions. The neutral end sees
        # either three momentum factors or two masses and a momentum.
        chain = matrix(y) @ middle @ matrix(x)
        L = np.einsum("nijk,iab,jbc,kcd->nad", A, last, chain, zero, optimize=True)
        R = m*m * np.einsum("nj,jab->nab", A[:, 0, :, 0], chain)
        tl = np.einsum("mab,nba->nm", sigma, L)
        tr = np.einsum("mab,nba->nm", adj, R)
        V[0] += charge*(tl+tr)
        V[1] += zl*tl+zr*tr
        # For a scalar the mass replaces either flanking momentum.
        if m:
            a = m*np.einsum("njk,jab,kba->n", A[:, 0], chain, zero)
            b = m*np.einsum("nij,iab,jba->n", A[:, :, :, 0], last, chain)
            S[0] += yukawa*(a+b)
            S[1] += -2j*iso*yukawa*(a-b)
    # Test charge conservation and the broken identity with all doublets.
    # The Goldstone vertex in this Feynman-gauge check is independent.
    if max(abs(V[0, :, 0])) > 2.e-10:
        raise ArithmeticError("Nonzero photon divergence")
    if max(abs(S[1]-1j*P[0]*V[1, :, 0]/sqrt(z))) > 2.e-10:
        raise ArithmeticError("Z and Goldstone projections differ")
    return V[0], V[1], S[0], S[1]

def point(lib, me, energy, cosine, bare):
    E = energy/2
    s = energy**2
    m = float(me)
    p1 = np.array([E, 0, 0, sqrt(E*E-m*m)])
    k = sqrt(E*E-w)
    p3 = np.array([E, k*sqrt(1-cosine**2), 0, k*cosine])
    p4 = metric*p3
    nu = p1-p3
    t = dot(nu, nu)
    terms = triangles(lib, me, s, p3, p4)
    de, ds, wave, aa, az, zz, scalar = np.stack([insertions(me, s, uv, bare) for uv in (True, False)]).T
    coef = [2*(de-ds)+wave, 2*de+wave-aa/s]
    gc = g*cw
    loops = {}
    for a, b, c, d in helicities:
        u, v = spinors(E, m, a, b)
        em, ep = WW(E, k, cosine, c, d)
        if (c,d) not in loops:
            loops[c,d] = vertex(terms, p3, p4, em, ep)
        A, Z, H, chi = loops[c,d]
        L = v[0] @ sigma @ u[0]
        R = v[1] @ adj @ u[1]
        ja = -e*(L+R)
        jz = g/cw*(-.5*L+sw*sw*(L+R))
        jh = m/vev*(v[0] @ u[1]+v[1] @ u[0])
        jx = 1j*m/vev*(v[0] @ u[1]-v[1] @ u[0])
        T = (p3-p4)*dot(em, ep)+2*dot(em, p4)*ep-2*dot(ep, p3)*em
        # The neutral tree is transverse. The charged tree contains
        # one massless neutrino. No neutral Goldstone occurs at tree level.
        Ga = e*(ja @ T)/s
        Gz = gc*(jz @ T)/(s-z)
        Gt = -g*g/(2*t)*(v[0]@matrix(ep)@matrix(nu, adj)@matrix(em)@u[0])
        Gh = jh*g*mw*dot(em, ep)/(s-h)
        tree = np.array([Ga+Gz, Gt, Gh])
        # Differentiate g, e, weak charges and denominator masses at
        # fixed external spinors, add the W residue once, and insert
        # neutral vacuum polarizations including BOTH mixed assignments.
        neutral = Ga*coef[1] + Gz*(coef[0]-zz/(s-z))
        neutral -= 2*ds*e*(ja @ T)/(s-z)
        neutral -= az*((gc*ja+e*jz) @ T)/(s*(s-z))
        neutral += (A @ (metric*ja))/s+((Z @ (metric*jz))-jx*chi)/(s-z)
        charged = Gt*coef[0]
        scalar_part = Gh*(coef[0]-scalar/(s-h))-jh*H/(s-h)
        loop = np.stack([neutral, charged, scalar_part])
        yield (a,b,c,d), tree, loop


def generate(library, path, bare=False):
    with path.open('w', newline='') as f:
        table = csv.writer(f, lineterminator="\n")
        names = ['neutral','charged','scalar']
        table.writerow(["beam","energy","cosine","h1","h2","h3","h4",
                        *("born_"+j for j in names), "born","uv_re","uv_im",
                        *(j+k for j in names+["total"] for k in ("_re","_im"))])
        for beam in ('e','x'):
            me = inputs['Me'] if beam=='e' else mp.mpf(35)
            for energy, cosine in product((400,500,750), (-.64,.30,.79)):
                born = 0.
                one = 0j
                uv = 0.
                for hspin, tree, loop in point(library, me, energy, cosine, bare):
                    if np.max(abs(tree.imag)) > 1.e-13:
                        raise ArithmeticError("Expected a real tree")
                    V = loop.sum(axis=0)
                    B = tree.real.sum()
                    uv = max(uv, abs(V[0]))
                    born += B*B/4
                    one += V[1]*B/2
                    table.writerow([beam, energy, cosine, *hspin, *tree.real, B, V[0].real, V[0].imag,
                                    *(v for p in [*loop[:,1],V[1]] for v in (p.real,p.imag))])
                if not bare and uv > 1.e-11:
                    raise ArithmeticError(f"Residual UV pole {uv}")
                print(beam, energy, cosine, born, one, uv, flush=True)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library', type=Path, help='compiled Fortran tensor interface')
    parser.add_argument('output', type=Path, help='signed helicity amplitudes')
    parser.add_argument('--bare', action='store_true', help='omit counterterms and W residue')
    args = parser.parse_args()
    generate(load(args.library), args.output, args.bare)
