#!/usr/bin/env python3
"""Independent Feynman and scalar-cut controls of the subthreshold h h h product."""
import argparse
import csv
from functools import lru_cache
from pathlib import Path
import sys

import sympy as sp

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent/"charged-decay-reference"))
import charged as ch

ew, mp = ch.ew, ch.mp
mp.mp.dps = 55
H, v, C, Terms = ew.h, ew.vev, ew.C, ew.Terms
born = -3*H/v


@lru_cache(None)
def triangle(s, a):
    """Equal sides and equal squared masses. Integrate over the barycentric angle."""
    offset = a-s/3
    if not a > 0 or not s > 0 or offset == 0:
        raise ValueError("Expected positive inputs away from the anomalous threshold")
    edge = mp.pi/3
    changes = [mp.mpf(0), edge]
    if s > 4*a:
        cut = mp.acos(mp.sqrt(-s/(12*offset)))
        changes.insert(1, cut)
    elif offset < 0:
        cut = 0
    else:
        cut = edge

    def logarithm(theta):
        z = 1+s/(12*offset*mp.cos(theta)**2)
        return mp.log(abs(z)) if z else 0

    # Real logarithm integrated on its two sides. Only the central
    # region in which the radial contour meets the pole has an i*pi.
    value = mp.quad(logarithm, changes)
    return -6*(value+1j*mp.pi*(edge-cut))/(mp.sqrt(3)*s)


def trace_check():
    """Check both traces before specializing any masses or projecting the pole."""
    a,s,D,A,B,T = sp.symbols("a s D A B T")
    x,y,z = sp.symbols("x y z")
    # x,y,z are inverse propagators of three equal-mass legs.
    # After a cancellation, translate the loop origin to a remaining
    # denominator. A symmetric bubble has first moment -p B0/2.
    reduce = {(0,0):B, (1,0):A, (2,0):s*A, (1,1):0,
              (0,0,0):T, (1,0,0):B, (1,1,0):A, (2,0,0):A+s*B/2,
              (2,1,0):s*A, (1,1,1):0}

    def integrate(expression, *powers):
        return sum(c*reduce[tuple(sorted(p, reverse=True))]
                   for p,c in sp.Poly(expression,*powers).terms())

    r,t,u = [(i+j+2*a-s)/2 for i,j in ((x,y),(y,z),(z,x))]
    # Product of two spinor traces gives an inner product. In the
    # vector case each pair of momentum projections gives its square.
    spin = a+r+t+u
    bubble = D-(2*a+x+y)/a+r*r/a**2
    vector = D-(3*a+x+y+z)/a+(r*r+t*t+u*u)/a**2-r*t*u/a**3
    checks = [integrate(spin,x,y,z)-(4*a-3*s/2)*T-3*B,
              integrate(bubble,x,y)-(D-1-s/a+s*s/(4*a*a))*B+s*A/(2*a*a),
              integrate(vector,x,y,z)-(D-1-3*s/(2*a)+s**3/(8*a**3))*T
              -3*s*(2*a-3*s)/(16*a**3)*B-3*s*A/(4*a**3)]
    if any(sp.cancel(x) != 0 for x in checks):
        raise ArithmeticError("Unexpected contraction of the closed spin sums")


def bosons(u):
    # The scalar triangle plus three choices of the cubic end of a
    # bubble. A closed neutral bubble has an exchange factor 1/2.
    proper = (-born)**3*triangle(H, H)+3*born**2/(2*v)*u.bubble(H,H,H).value
    tadpole = 3*H*u.A(H)/2
    for a, multiplicity in ((ew.w, 2), (ew.z, 1)):
        A, B, T = u.A(a), u.bubble(H,a,a).value, triangle(H,a)
        # Trace of three massive polarization tensors in the triangle
        # and of two in the bubble. Only the latter has a D*UV product.
        three = ((3-3*H/(2*a)+H**3/(8*a**3))*T
                 + 3*H*(2*a-3*H)/(16*a**3)*B+3*H/(4*a**3)*A)
        two = (3-H/a+H**2/(4*a**2))*B-2-H/(2*a**2)*A
        proper += multiplicity*((2*a/v)**3*three+3*(2*a/v)**2/(2*v)*two)
        tadpole += multiplicity*a*(ew.dim(A)-A)
    t = u.counterterms()
    dt = -C*tadpole/v
    ct = born*((t["dM2_H"]+dt/v)/H-t["dv_over_v"]+3*t["dZ_HH"]/2)
    return C*proper, ct


def fermions(u, scale):
    # Two orientations and one closed-line minus sign. Opposite
    # chiralities insert the mass, adjacent momentum links have
    # tr(P_i adj(P_j)) = 2 p_i.p_j for each spinor trace.
    proper = dm = dt = Terms()
    for field, (m, _, _) in ch.species.items():
        if not m:
            continue
        a, n = m*m, ch.colors[field]
        A, B, T = u.A(a), u.bubble(H,a,a).value, triangle(H,a)
        trace = 4*m*((4*a-3*H/2)*T+3*B)
        proper -= 2*n*(m/v)**3*trace
        dt += 4*n*a*A/v
        dm -= 2*n*a/v**2*(2*A+(4*a-H)*B)
    dm = Terms(dm.uv, dm.ir, mp.re(dm.finite))
    pole, finite = ch.closed(scale, True), ch.closed(scale, False)
    wave = Terms(pole["dZ_HH"], 0, finite["dZ_HH"])
    dv = Terms(pole["dv_over_v"], 0, finite["dv_over_v"])
    ct = born*(C*(dm+dt/v)/H-dv+3*wave/2)
    return C*proper, ct


def write(path, titles, data):
    with path.open("w") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(titles.split())
        for row in data:
            table.writerow([x if isinstance(x,str) else mp.nstr(x,22) for x in row])


def generate(folder):
    trace_check()
    rows, previous, residuals = [], {}, []
    for scale in (1,2):
        u = ew.Unitary(ew.mz, ew.mw, ew.mh, 4*mp.pi/ew.e**2, scale*ew.mz)
        b, f = bosons(u), fermions(u, scale)
        full = tuple(x+y for x,y in zip(b,f))
        for sector, (x,y) in (("bosons",b), ("fermions",f), ("full",full)):
            out = x+y
            residuals.extend([abs(out.uv),abs(out.ir),abs(mp.im(y.finite))])
            if scale == 1:
                previous[sector] = out.finite
            else:
                residuals.append(abs(out.finite-previous[sector]))
            rows.append([sector,scale*ew.mz,born,x.uv,mp.re(x.finite),mp.im(x.finite),
                         y.uv,mp.re(y.finite),out.uv,out.ir,mp.re(out.finite),mp.im(out.finite)])
    if max(residuals)>mp.mpf("1e-34"):
        raise ArithmeticError("Subtraction or scale failed "+str(residuals))
    masses = [H,ew.w,ew.z]+[m*m for m,_,_ in ch.species.values() if m]
    controls = [(a,H) for a in masses]
    controls.extend((mp.mpf(1),mp.mpf(s)) for s in ("2.99","3.01","3.9","4.1","8"))
    triangles = []
    for a,s in controls:
        value = triangle(s,a)
        if (s<3*a and mp.im(value)!=0) or (s>3*a and mp.im(value)>=0):
            raise ArithmeticError("Incorrect triangle sheet")
        triangles.append([a,s,mp.re(value),mp.im(value)])
    print(len(rows), "amplitudes,", len(triangles), "triangles, largest residual", max(residuals))
    write(folder/"reference.csv", "sector mu born proper_uv proper_re proper_im ct_uv ct_re uv ir re im", rows)
    write(folder/"triangles.csv", "mass2 s re im", triangles)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    options = parser.parse_args()
    generate(options.output)
