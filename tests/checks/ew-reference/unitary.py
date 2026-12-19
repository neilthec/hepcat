#!/usr/bin/env python3
"""Ordinary unitary-gauge Feynman diagrams for the bosonic two-point functions.

This independent test uses tensor propagators and the quartic interactions
of the gauge and Higgs kinetic terms. The photon uses the metric numerator.
Only scalar integrals, inputs and the OS prescription are shared with the
Feynman-gauge reference. No HEPCAT code or production answers are used.
"""

import argparse
import csv
from functools import lru_cache
import sys

import sympy as sp

from reference import Bosons, Terms, mp


def fields(value):
    """Render at 20 digits and suppress roundoff in vanishing Ward sums."""
    components = value.uv, value.ir, mp.re(value.finite), mp.im(value.finite)
    return [mp.nstr(mp.chop(x, tol=mp.mpf('1e-45')), 20) for x in components]


def numerator_for(kind, K, L, s, a, b, d):
    """Project onto the d-1 directions transverse to the external momentum."""
    X = (2*s*(K+L)-s**2-(K-L)**2)/(4*s*(d-1))
    if kind in ('VV', 'VA'):
        # The transverse three-vector vertex V has the three terms
        # e (p-k)^T + 2(e.k) I - (k+2p) e^T. Contract the two copies
        # with I-k k^T/a and I-(k+p)(k+p)^T/b. A photon uses I.
        bare = 4*s+K+L+(4*d-6)*X
        left = (s-L)**2 + (2*s-L)*X
        right = (s-K)**2 + (2*s-K)*X
        both = s**2*X
        if kind=='VA':
            return bare-left/a
        return bare-left/a-right/b+both/(a*b)
    if kind=='VH':
        return 1-X/a
    if kind=='HVV':
        # Trace of two equal-mass vector projectors in the scalar bubble.
        return d-(K+L)/a+(K+L-s)**2/(4*a*a)
    raise ValueError(kind)


@lru_cache(None)
def reduce_diagram(kind):
    """Derive scalar coefficients for a numerator over (K-a)(L-b).

    K=k^2, L=(k+p)^2 and s=p^2. The angular projection X is the
    average of (e.k)^2 over d-1 directions transverse to p, e.e=1.
    All expressions are contracted in analytic scalar products.
    """
    K,L,a,b,s,d,y = sp.symbols('K L a b s d y')
    numerator = numerator_for(kind, K, L, s, a, b, d)

    def pinch(poly, own, other):
        # The y^0 term still has both denominators. All terms containing
        # both inverse propagators integrate to scaleless polynomials.
        # For a one-denominator integral use <(p.k)^2> = s k^2/d.
        series = sp.Poly(poly, y)
        if series.degree()>3:
            raise ValueError('unexpected numerator rank')
        mean = s+own-other
        return (series.nth(1)+mean*series.nth(2)
                +(mean**2+4*s*own/d)*series.nth(3))

    B = numerator.subs({K:a,L:b})
    A1 = pinch(numerator.subs({K:a,L:b+y}),a,b)
    A2 = pinch(numerator.subs({K:a+y,L:b}),b,a)
    if kind == 'VA':
        B,A1,A2 = B.subs(b,0),A1.subs(b,0),sp.Integer(0)
    # The apparent s=0 poles combine exactly into [B(s)-B(0)]/s.
    # Check the identity before reducing d, including the rational part.
    def separate(expr):
        scaled = sp.cancel(s*expr)
        pole = scaled.subs(s,0)
        return sp.cancel((scaled-pole)/s), pole
    B,p = separate(B)
    A1,r = separate(A1)
    A2,t = separate(A2)
    gap = a if kind == 'VA' else a-b
    if sp.cancel(r*gap+p) or (kind!='VA' and sp.cancel(t*gap-p)):
        raise ValueError('spurious pole in scalar reduction')

    regular = [B, A1, A2, p]
    # A0(a) has UV coefficient a, B0 has 1, the difference has zero.
    # The finite local correction comes from d = 4 - 2 epsilon.
    local = -2*sp.diff(B + a*A1 + b*A2, d)
    coeff = [sp.cancel(q.subs(d,4)) for q in [*regular,local]]
    slopes = [sp.diff(q,s) for q in coeff]
    return sp.lambdify((s,a,b), [*coeff,*slopes], 'mpmath', cse=True)


class Unitary(Bosons):
    """Sigma_T and Sigma_H with one-point insertions canceled."""
    def A(self,a):
        return (self.log(a)+1)*a if a else Terms()

    def loop(self,kind,s,a,b,slope):
        u,v,r,t,q,du,dv,dr,dt,dq = reduce_diagram(kind)(s,a,b)
        bubble = self.bubble(s,a,b)
        if slope:
            return (u*bubble.slope + du*bubble.value + dv*self.A(a)
                    + dr*self.A(b) + t*bubble.difference_slope
                    + dt*bubble.difference + dq)
        return u*bubble.value+v*self.A(a)+r*self.A(b)+t*bubble.difference+q

    def sigma(self,channel,s,slope=False):
        s = mp.mpf(s)
        if not mp.isfinite(s):
            raise ValueError('Expected a real finite invariant')
        w,z,h = self.w,self.z,self.h
        c = w/z
        d = 1-c
        def A(x):
            return Terms() if slope else self.A(x)
        def contact(x):
            # (D-1)^2/D at D=4-2 eps multiplies the vector one-point
            # integral after the quartic gauge vertex is contracted.
            return (9*A(x)/4-15*x/8) if not slope else Terms()
        def VH(x):
            return x*self.loop('VH',s,x,h,slope) + A(h)/4
        def HVV(x):
            trace = 3*A(x)-2*x if not slope else Terms()
            return x*self.loop('HVV',s,x,x,slope)+trace/2
        if channel in ('AA','AZ','ZZ'):
            pair = 2*contact(w)-self.loop('VV',s,w,w,slope)
            if channel=='AA':
                value = pair
            elif channel=='AZ':
                value = mp.sqrt(c/d)*pair
            else:
                value = (c*pair+VH(z)/c)/d
        elif channel=='WW':
            value = ((contact(w)+c*contact(z)-c*self.loop('VV',s,w,z,slope)
                      + VH(w))/d - self.loop('VA',s,w,0,slope))
        elif channel=='HH':
            scalar = self.bubble(s,h,h)
            b = scalar.slope if slope else scalar.value
            value = (HVV(w)+HVV(z)/(2*c)+3*h*(3*h*b+A(h))/(8*w))/d
        else:
            raise ValueError('Unknown channel')
        return value*self.prefactor


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    out = parser.add_mutually_exclusive_group()
    out.add_argument('--counterterms',action='store_true')
    out.add_argument('--timelike',metavar='E')
    args = parser.parse_args()
    mp.mp.dps = 55
    model = Unitary()
    writer = csv.writer(sys.stdout,lineterminator='\n')
    if args.counterterms:
        writer.writerow(['name','uv','ir','finite','imag'])
        for key,value in model.counterterms().items():
            writer.writerow([key,*fields(value)])
        return
    writer.writerow(['channel','s','uv','ir','finite','imag','duv','dir','dfinite','dimag'])
    for key,s,value,derivative in model.samples(args.timelike):
        writer.writerow([key,mp.nstr(s,25),*fields(value),*fields(derivative)])


if __name__ == '__main__':
    main()
