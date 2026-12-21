#!/usr/bin/env python3
"""Model-1 two-point reference from independent two-component contractions."""
import csv
from functools import lru_cache
from pathlib import Path
import sys

import sympy as sp

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "ew-pair-weak-reference"))
import shifts as ew

mp, R, T = ew.mp, ew.mp.mpf, ew.Terms
C, e, sw, cw, v = ew.C, ew.e, ew.sw, ew.cw, ew.vev
w, z, h = ew.w, ew.z, ew.h
strong = ew.model["GG"]
species = {}
for up, down, key, mate in (("u", "d", "Mu", "Md"), ("c", "s", "Mc", "Ms"),
                            ("t", "b", "Mtp", "Mb"), ("ne", "e", None, "Me"),
                            ("nm", "m", None, "Mm"), ("nl", "l", None, "Ml")):
    a, b = ew.model[key] if key else R(0), ew.model[mate]
    q = R(2)/3 if key else R(0)
    species[up] = a, b, q, R(".5"), 3 if key else 1
    species[down] = b, a, q-1, R("-.5"), 3 if key else 1

model = ew.unitary
A = model.A
zero = R(0)
points = (("space", R(-1600)), ("time", R(1600)), ("high", R(250000)))


def measure(t):
    return max(map(abs, (t.uv, t.ir, t.finite)))


def real(t):
    return T(t.uv, t.ir, mp.re(t.finite))


def dim(t):
    # The IR pole of the on-shell derivative contributes too.
    return 4*t-2*(t.uv+t.ir)


def open_line(field, sector, s):
    m, n, q, t, nc = species[field]
    currents = []
    if sector in ("weak", "full"):
        currents += [("W", w, n, e/(mp.sqrt(2)*sw), 0),
                     ("Z", z, m, e*(t-q*sw**2)/(sw*cw), -e*q*sw/cw)]
        if m:
            currents.append(("h", h, m, m/v, m/v))
    if sector in ("qed", "full") and q:
        currents.append(("A", 0, m, e*q, e*q))
    if sector in ("qcd", "full") and nc == 3:
        g = strong*mp.sqrt(R(4)/3)
        currents.append(("G", 0, m, g, g))

    value, derivative = [T()]*3, [T()]*3
    for name, b, f, left, right in currents:
        a = f*f
        bb = model.bubble(s, a, b)
        # q+k=p. Averages of q parallel to p obtained by cancelling
        # 2 p.q = s+q^2-k^2. Divided differences regularize s=0.
        B, dB = bb.value, bb.slope
        Q = (B+(a-b)*bb.difference)/2
        dQ = (dB+(a-b)*bb.difference_slope)/2
        if name == "h":
            kinetic, mass, dk, dm = -Q, -B, -dQ, -dB
        else:
            kinetic, mass = 2*Q-dim(Q), dim(B)
            dk, dm = 2*dQ-dim(dQ), dim(dB)
            if b:
                # k adj(q) k = 2 k.q k - k^2 q. This gives a tadpole
                # and the first moment of k, whose coefficient is B-Q.
                kinetic += (b*B+A(a)-(s-a)*(B-Q))/b
                mass -= B+A(a)/b
                dk += dB-((B-Q)+(s-a)*(dB-dQ))/b
                dm -= dB
        for row, k, u in ((value, kinetic, mass), (derivative, dk, dm)):
            row[0] += C*left*left*k
            row[1] += C*right*right*k
            row[2] += C*left*right*f*u
    return value, derivative


@lru_cache(None)
def projected(kind):
    """Independent inverse-denominator reduction for two equal units of spin."""
    K, L, a, b, s, d, y = sp.symbols("K L a b s d y")
    # l=k+p. The longitudinal cubic coupling times sqrt(s) acts as
    # (L-K)I + k k^T - l l^T. Project each massive vector separately.
    kl = (K+L-s)/2
    gram = K*L-kl**2
    if kind in ("VV", "VA"):
        num = (d-2)*(L-K)**2+K**2+L**2-2*kl**2-L*gram/a
        if kind == "VV":
            num -= K*gram/b
        num /= s
    elif kind == "VH":
        num = 1-(L-K-s)**2/(4*s*a)
    elif kind in ("FT", "FP"):
        # The sum of the two oriented traces retains the symmetric
        # p-independent same-chirality product. The mass term is separate.
        x = gram/(s*(d-1)) if kind == "FT" else ((L-K)**2-s**2)/(4*s)
        num = 4*x-2*kl
    else:
        raise ValueError(kind)

    def pinch(poly, own, other):
        series = sp.Poly(poly, y)
        assert series.degree() <= 3
        center = s+own-other
        return (series.nth(1)+center*series.nth(2)
                +(center**2+4*s*own/d)*series.nth(3))

    # A term cancelling both denominators integrates to a scaleless
    # polynomial. In the remaining tadpole the squared angle averages to 1/d.
    parts = (num.subs({K: a, L: b}), pinch(num.subs({K: a, L: b+y}), a, b),
             pinch(num.subs({K: a+y, L: b}), b, a))
    regular, poles = [], []
    for term in parts:
        poly = sp.cancel(s*term)
        poles.append(poly.subs(s, 0))
        regular.append(sp.cancel((poly-poles[-1])/s))
    assert not sp.cancel(poles[0]+(a-b)*poles[1])
    assert not sp.cancel(poles[0]-(a-b)*poles[2])
    local = -2*sp.diff(regular[0]+a*regular[1]+b*regular[2], d)
    coeff = [sp.cancel(x.subs(d, 4)) for x in (*regular, poles[0], local)]
    # The derivative of a massive + massless pair at the massive pole
    # also has a soft pole. Preserve its D-dependent numerator.
    soft = -2*sp.diff(parts[0], d).subs(d, 4) if kind == "VA" else 0
    return sp.lambdify((s, a, b), [*coeff, *(sp.diff(q, s) for q in coeff), soft],
                        "mpmath", cse=True)


def contraction(kind, s, a, b, slope):
    x, y, u, t, j, dx, dy, du, dt, dj, soft = projected(kind)(s, a, b)
    bb = model.bubble(s, a, b)
    if slope:
        return (x*bb.slope+dx*bb.value+dy*A(a)+du*A(b)
                +dt*bb.difference+t*bb.difference_slope+dj+soft*bb.slope.ir)
    return x*bb.value+y*A(a)+u*A(b)+t*bb.difference+j

def bosons(channel, projection, s, slope):
    if projection == "T":
        return model.sigma(channel, s, slope)

    def local(x):
        return T() if slope else 9*A(x)/4-15*x/8

    def mixed(x):
        return x*contraction("VH", s, x, h, slope)+(T() if slope else A(h)/4)

    neutral = 2*local(w)-contraction("VV", s, w, w, slope)
    assert measure(neutral) < R("1e-35")
    if channel in ("AA", "AZ"):
        return C*e**2*(1 if channel == "AA" else cw/sw)*neutral
    if channel == "ZZ":
        return C*(e/sw)**2*(cw**2*neutral+mixed(z)/cw**2)
    assert channel == "WW"
    return C*(e/sw)**2*(local(w)+cw**2*local(z)+mixed(w)
                         -cw**2*contraction("VV", s, w, z, slope)
                         -sw**2*contraction("VA", s, w, zero, slope))


def closed(channel, projection, s, slope):
    result = T()
    for m, n, q, t, nc in species.values():
        a = m*m
        if channel == "HH":
            if not m:
                continue
            # Two orientations of the like-end mass plus momentum trace.
            bb = model.bubble(s, a, a)
            pair = ((4*a-s)*bb.slope-bb.value if slope
                    else 2*A(a)+(4*a-s)*bb.value)
            result -= 2*nc*C*(m/v)**2*pair
            continue
        if channel == "WW":
            if t < 0:
                continue
            b = n*n
            same, flip = (e/sw)**2/2, zero
        else:
            n, b = m, a
            if not q and channel != "ZZ":
                continue
            zl, zr = e*(t-q*sw**2)/(sw*cw), -e*q*sw/cw
            l1, r1 = (zl, zr) if channel == "ZZ" else (e*q, e*q)
            l2, r2 = (e*q, e*q) if channel == "AA" else (zl, zr)
            same, flip = l1*l2+r1*r2, l1*r2+r1*l2
        if a == b == 0:
            # Massless chiral bubble. At zero transfer separate the
            # scaleless slope into UV minus IR before setting their sum to 0.
            if projection == "P":
                continue
            if not s:
                pair = T(1, -1) if slope else T()
            else:
                pair = T(1, 0, mp.log(z/abs(s))+R(5)/3+(mp.j*mp.pi if s > 0 else 0))
                pair = pair-1 if slope else s*pair
            result += 2*nc*C*same*pair/3
        else:
            bb = model.bubble(s, a, b)
            term = same*contraction("F"+projection, s, a, b, slope)
            term += 2*m*n*flip*(bb.slope if slope else bb.value)
            if projection == "P" and channel in ("AA", "AZ"):
                assert measure(term) < R("1e-35")
            result += C*nc*term
    return result


def write(path):
    def fields(x):
        return [mp.nstr(mp.chop(y, tol=R("1.e-35")), 24)
                for y in (x.uv, x.ir, mp.re(x.finite), mp.im(x.finite))]

    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("kind,field,sector,point,s,projection,uv,ir,re,im".split(","))

        def emit(kind, field, sector, point, s, name, result):
            writer.writerow([kind, field, sector, point, mp.nstr(s, 24), name, *fields(result)])

        for name, (m, _, q, _, nc) in species.items():
            sectors = ["full", "weak"]+["qed"]*bool(q)+["qcd"]*(nc == 3)
            for sector in sectors:
                for point, s in (*points, ("pole", m*m)):
                    u, d = open_line(name, sector, s)
                    for k, x, y in zip("LRS", u, d):
                        emit("open", name, sector, point, s, k, x)
                        emit("open", name, sector, point, s, "d"+k, y)
                    if point == "pole":
                        common = s*(d[0]+d[1])+2*m*d[2]
                        shifts = [u[0]+common, u[1]+common, -m*(u[0]+u[1])/2-u[2]]
                        for k, x in zip(("ZL", "ZR", "dm"), shifts):
                            emit("open", name, sector, point, s, k, real(x))

        for name, mass in (("AA", zero), ("AZ", z), ("ZZ", z), ("WW", w), ("HH", h)):
            grid = [*points, ("pole", mass)]
            if name == "AZ":
                grid.append(("zero", zero))
            for sector in ("bosons", "fermions", "full"):
                for point, s in grid:
                    for projection in ("T",) if name == "HH" else ("T", "P"):
                        for slope in (False, True):
                            u = T()
                            if sector != "fermions":
                                u += bosons(name, projection, s, slope)
                            if sector != "bosons":
                                u += closed(name, projection, s, slope)
                            if not s and not slope:
                                assert measure(u) < R("1e-34")
                            emit("ew", name, sector, point, s, "d"*slope+projection, u)


if __name__ == "__main__":
    write(Path(sys.argv[1]))
