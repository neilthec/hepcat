#!/usr/bin/env python3
"""Independent one-loop static Pauli moments, normalized to the tree charge."""
import csv
from pathlib import Path
import sys

import mpmath as mp

mp.mp.dps = 80
R = mp.mpf
Q = R(1)/3
ROOT = Path(__file__).resolve().parents[3]
P = {key.strip(): R(value) for key, value, *_ in
     (row.split('|') for row in (ROOT/'models/vars1.mdl').read_text().splitlines()[3:]
      if '|' in row)}
E, GS, SW, W, H = (P[k] for k in ('EE','GG','SW','MW','Mh'))
CW = mp.sqrt(1-SW**2)
Z = W/CW
VEV = 2*W*SW/E
C = 1/(8*mp.pi**2)


def species():
    for field in ('e','m','l'):
        yield field, P['M'+field], R(0), R(-1), R(0)
    for up, down in [('u','d'),('c','s'),('t','b')]:
        u, d = P['Mtp' if up=='t' else 'M'+up], P['M'+down]
        yield up, u, d, 2*Q, -Q
        yield down, d, u, -Q, 2*Q


def check(a, b, label):
    if not mp.isfinite(a) or not mp.isfinite(b) or abs(a-b)>R('1e-34')*max(abs(a),abs(b)):
        raise ValueError(f'{label}: {mp.nstr(a,40)} vs {mp.nstr(b,40)}')


def moment(r, p, numerator):
    """Integral N(x)/(1-x+p*x-r*x*(1-x)-i0), with a cubic numerator."""
    edge = (1+mp.sqrt(p))**2
    if r == edge:
        raise ValueError('The two-body cut is at threshold')
    if r < edge:
        return mp.quad(lambda x: numerator(x)/(1-x+p*x-r*x*(1-x)), [0,1])

    # Subtract both simple poles analytically. The remaining polynomial
    # is linear, so its integral equals its midpoint value.
    gap = mp.sqrt((r-p-1)**2-4*p)
    low, high = ((1+r-p+k*gap)/(2*r) for k in (-1,1))
    if not (0 < low < high < 1):
        raise ValueError('Expected two interior roots')
    half = R(1)/2
    finite = numerator(half)/(1-half+p*half-r/4)
    discontinuity = R(0)
    for x, slope in ((low,-gap),(high,gap)):
        finite += numerator(x)/slope*(mp.log((1-x)/x)-1/(half-x))
        discontinuity += mp.pi*numerator(x)/abs(slope)
    value = finite + mp.j*discontinuity

    # Independent contour. Its imaginary displacement gives Im D < 0 on
    # both crossings, directly testing the sign as well as the magnitude.
    def integrand(x):
        slope = p-1+r*(2*x-1)
        z = x-mp.j*x*(1-x)*slope/4
        dz = 1-mp.j*((1-2*x)*slope+2*r*x*(1-x))/4
        return dz*numerator(z)/(1-z+p*z-r*z*(1-z))
    with mp.workdps(55):
        check(value,mp.quad(integrand,[0,low,(low+high)/2,high,1]),'open cut')
    return value


def charged(r, p):
    """Two Feynman-parameter numerators for a pure left-handed charged coupling."""
    def fermion(x):
        return 2*x*(1-x)*(x-2)+x*x*((1-x)*(r+p)-2*p)

    def vector(x):
        u = 1-x
        return 2*u*u*(1+u)-u*x*(u*(r+p)-2*p)

    return (moment(r,p,fermion) if p else R(0)), moment(r,p,vector)


def neutral(r):
    """Individual vector and axial projections with equal internal and external masses."""
    return (moment(r,r,lambda x: 2*x*x*(1-x)),
            moment(r,r,lambda x: 2*x*(1-x)*(x-4)-4*r*x**3))


def triangle(r, p):
    """Yu and Zhou, Eq. (10). The physical cut uses log(-u+i0)."""
    d = (r-p-1)**2-4*p
    gap = mp.sqrt(d)
    return d, gap/r*mp.log((1-r+p+gap)/(2*mp.sqrt(p)))


def closed_charged(r, p, q):
    """Independent closed FV+ expression, Eq. (24), with q = -Q_W/Q_ext."""
    if p == 0:
        if q != -1 or not 0 < r < 1:
            raise ValueError('This endpoint requires a neutral massless fermion')
        # Take the limit p -> 0 in the closed form before comparison.
        return (8+r-4/r-2*(2-5*r+3*r*r)*mp.log1p(-r)/r**2)/(2*r)
    d, L = triangle(r,p)
    a = (r-2)**2+3*r*p-2*p*(1+p)
    b = (2+r*(2*q-3-3*q*r)+p*(-3+r*(2-q)+r*r*(1+q))
         -r*p*p*(2+q)+p**3)
    c = ((1+q*r)*(2-5*r+3*r*r)
         +p*(-5+r*(4+r+r*r+q*(-3+r+r*r)))
         +p*p*(3-2*r-r*r*(3+2*q))+p**3*(1+r*(3+q))-p**4)
    return (-2*q*(2+r+p)-a/r-mp.log(p)*b/r**2-2*L*c/(r*d))/(2*r)


def closed_neutral(r):
    """Equal-mass FV functions, Eqs. (21) to (24)."""
    d, L = triangle(r,r)
    odd = -4+2*r-2*mp.log(r)/r*(1-r)-4*L/d*(1-3*r)
    even = (-(2*r*r-6*r+4)/r-2*mp.log(r)/r**2*(1-3*r+r*r)
            -4*L/(r*d)*(1-5*r+5*r*r))
    return (even+odd)/(2*r), (even-odd)/(2*r)


def closed_scalar(r):
    """Equal-mass FS functions, Eqs. (6) to (9)."""
    d, L = triangle(r,r)
    return (3-2/r+(3*r-1)*mp.log(r)/r**2+2*L/(r*d)*(-1+5*r-4*r*r))/(2*r)


def evaluate(field, m, n, charge, partner):
    photon = C*(E*charge)**2
    gluon = 4*Q*C*GS**2 if abs(charge)<1 else R(0)
    h = (m/H)**2
    scalar = moment(h,h,lambda x: x*x*(2-x))
    check(scalar,closed_scalar(h),field+' Higgs')
    higgs = C*h*(m/VEV)**2*scalar
    r = (m/Z)**2
    v, a = neutral(r)
    V, A = closed_neutral(r)
    check(v,V,field+' Z vector')
    check(a,A,field+' Z axial')
    spin = mp.sign(charge)/2
    z = C*r*(E/(SW*CW))**2*((spin/2-charge*SW**2)**2*v+(spin/2)**2*a)
    r, p = (m/W)**2, (n/W)**2
    f, b = charged(r,p)
    if p:
        check(f,closed_charged(r,p,0),field+' charged fermion')
    check(b,closed_charged(r,p,-1),field+' charged boson')
    q = -(charge-partner)/charge
    check((1+q)*f-q*b,closed_charged(r,p,q),field+' complete W')
    strength = C*r*E**2/(4*SW**2)
    wf, wb = strength*partner/charge*f, strength*(-q)*b
    ew = photon+higgs+z+wf+wb
    return m,n,charge,photon,gluon,higgs,z,wf.real,wf.imag,wb.real,wb.imag,ew.real,ew.imag


def main():
    tiny = R('1e-40')
    for limit,value in zip((-4*Q,5*Q,2*Q,-10*Q),
                           (*charged(tiny,tiny),*neutral(tiny))):
        check(limit,value,'light-fermion asymptote')
    output = csv.writer(sys.stdout,lineterminator='\n')
    output.writerow(('field mass partner_mass charge photon gluon higgs z w_fermion_re w_fermion_im '
                     'w_vector_re w_vector_im ew_re ew_im').split())
    for field,*args in species():
        output.writerow([field,*[mp.nstr(x,22) for x in evaluate(field,*args)]])


if __name__ == '__main__':
    main()
