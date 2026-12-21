#!/usr/bin/env python3
"""Parameter moments for the null-transfer AWW vertex, in units of MW."""
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
import numpy as np
from mpmath import mp

mp.dps = max(mp.dps,50)


class Denominator:
    """D(z)=a+(b-a-s) z+s z² with s=0 or 1. Use the -i0 prescription."""

    def __init__(self,a,b,s,mu2):
        self.scale = mp.mpf(mu2)
        a,b,s = map(mp.mpf,(a,b,s))
        self.poly = [a,b-a-s,s]
        self.cuts = []
        self.roots = []
        if s:
            mid = (s+a-b)/(2*s)
            delta = mp.sqrt(mid*mid-a/s)
            self.roots = [mid-delta,mid+delta]
            if delta.imag==0:
                self.cuts = [z for z in self.roots if 0<z<1]
        elif a!=b:
            raise ValueError("The neutral bubble requires equal masses")

    @lru_cache(None)
    def logarithm(self,n):
        """Integral of z^n log(mu²/(D-i0))."""
        a,_,s = self.poly
        if not s:
            return mp.log(self.scale/a)/(n+1)
        def integral(z,j):
            return z**(j+1)/(j+1)*(mp.log(z)-mp.mpf(1)/(j+1)) if z else 0
        value = mp.log(self.scale/s)/(n+1)
        for r in self.roots:
            for j in range(n+1):
                value -= comb(n,j)*r**(n-j)*(integral(1-r,j)-integral(-r,j))
        endpoints = [0,*self.cuts,1]
        disc = 0
        for lo,hi in zip(endpoints,endpoints[1:]):
            if mp.polyval(self.poly[::-1],(lo+hi)/2)<0:
                disc += (hi**(n+1)-lo**(n+1))/(n+1)
        return mp.re(value)+mp.j*mp.pi*disc

    def inverse(self,n):
        """Integral of z^n/(D-i0), n>=1. Handle the soft double root separately."""
        a,_,s = self.poly
        x,y = self.roots
        def primitive(r):
            value = sum(r**j/(n-j) for j in range(n))
            return value + (r**n*mp.log((1-r)/(-r)) if r else 0)
        val = mp.re((primitive(y)-primitive(x))/(s*(y-x)))
        disc = sum(r**n/abs(2*s*r+self.poly[1]) for r in self.cuts)
        return val+mp.j*mp.pi*disc

    @lru_cache(None)
    def integral(self,N,pairs,n):
        """z^n with a symmetrized product of metric pairs, before contractions."""
        n += N-2
        order = pairs+2-N
        if order<0:
            if self.roots==[0,0]:
                if n==1:
                    return np.array([0.,mp.log(self.scale)/2,.5],complex)
                return np.array([0.,-1/(n-1),0.],complex)
            return np.array([0.,-self.inverse(n),0.],complex)
        harmonic = sum(mp.mpf(1)/i for i in range(1,order+1))
        poly = [mp.mpf(1)]
        for _ in range(order):
            poly = [sum(poly[j]*self.poly[i-j] for j in range(len(poly)) if 0<=i-j<=2)
                    for i in range(len(poly)+2)]
        pole = sum(c/(n+i+1) for i,c in enumerate(poly))
        finite = harmonic*pole+sum(c*self.logarithm(n+i) for i,c in enumerate(poly) if c)
        return np.array([pole,finite,0.],complex)/(2**pairs*factorial(order))


def wick(ix):
    """Split physical Cartesian powers into metric pairs and a shift."""
    for pairs in product(*(range(i//2+1) for i in ix)):
        weight = (-1)**sum(pairs[1:])
        for n,m in zip(ix,pairs):
            weight *= factorial(n)//(factorial(n-2*m)*factorial(m)*2**m)
        yield sum(pairs),weight,tuple(i-2*j for i,j in zip(ix,pairs))


def moments(N,a,b,s,mu2,A,B):
    """Mean loop momentum z(A+x B), 0<=x<=1. For a bubble B vanishes."""
    den = Denominator(a,b,s,mu2)
    @lru_cache(None)
    def mean(ix):
        # Integrate the binomial product over x exactly.
        if not any(ix):
            return 1.
        i = next(j for j,v in enumerate(ix) if v)
        if A[i]==0 and B[i]==0:
            return 0.
        poly = [1.]
        for axis,n in enumerate(ix):
            for _ in range(n):
                p,q = A[axis],B[axis]
                poly = [p*poly[0],*[p*y+q*x for x,y in zip(poly,poly[1:])],q*poly[-1]]
        return sum(c/(i+1) for i,c in enumerate(poly))

    @lru_cache(None)
    def lookup(ix,extra=0):
        value = np.zeros(3,complex)
        for pairs,weight,r in wick(ix):
            factor = weight*mean(r)
            if factor:
                value += factor*den.integral(N,pairs+extra,sum(r))
        return value
    return lookup
