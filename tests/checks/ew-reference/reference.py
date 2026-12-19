#!/usr/bin/env python3
"""Independent bosonic EW reference. Ordinary Feynman gauge (not background field).

Reference equations are Denner, arXiv:0709.1075, App. B, (B.1) to (B.5).
The mixed amplitude here uses the HEPCAT photon sign, opposite to Eq. (B.2).
All squared masses and the external invariant are in GeV^2.
"""

import argparse
import csv
from dataclasses import dataclass
from functools import lru_cache
import sys

import mpmath as mp


@dataclass(frozen=True)
class Terms:
    """Coefficients multiplying Delta_UV, Delta_IR and 1, in that order."""
    uv: object = 0
    ir: object = 0
    finite: object = 0

    def __add__(self, other):
        if not isinstance(other, Terms):
            other = Terms(finite=other)
        return Terms(self.uv + other.uv, self.ir + other.ir, self.finite + other.finite)

    __radd__ = __add__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, scalar):
        return Terms(self.uv * scalar, self.ir * scalar, self.finite * scalar)

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        return self * (mp.mpf(1)/scalar)


@dataclass(frozen=True)
class Bubble:
    value: Terms
    slope: Terms
    difference: Terms       # [B(s)-B(0)]/s
    difference_slope: Terms


class Bosons:
    def __init__(self, mz='91.188', mw='80.41900244575616', mh='125',
                 alpha_inv='132.507', mu=None):
        mz,mw,mh,inv,scale = map(mp.mpf,(mz,mw,mh,alpha_inv,mz if mu is None else mu))
        if not (mw < mz and all(mp.isfinite(x) and x > 0 for x in (mw,mz,mh,inv,scale))):
            raise ValueError("Expected 0 < MW < MZ and positive MH, alpha, mu")
        self.z,self.w,self.h = mz*mz,mw*mw,mh*mh
        self.mu2 = scale*scale
        self.prefactor = 1/(4*mp.pi*inv)

    def log(self, a):
        return Terms(1, 0, mp.log(self.mu2/a))

    @lru_cache(512)
    def bubble(self, s, a, b):
        """Evaluate B0 and its s derivative without a tensor library."""
        if a < b:
            return self.bubble(s, b, a)
        if not b:
            base = self.log(a) + 1
            if s == 0:
                d = Terms(finite=1/(2*a))
                return Bubble(base, d, d, Terms(finite=1/(6*a*a)))
            if s == a:
                # In the derivative on the mass shell the remaining parameter
                # integral is int_0^1 x^(-1-2 eps) (1-x) dx.
                value = base + 1
                d = Terms(0, -mp.mpf('0.5'), -1-mp.log(self.mu2/a)/2)/a
            else:
                u = mp.log(abs(1-s/a)) - (mp.j*mp.pi if s > a else 0)
                value = base + 1 + (a/s-1)*u
                d = Terms(finite=-a*u/(s*s)-1/s)
            diff = (value-base)/s
            return Bubble(value, d, diff, (d-diff)/s)

        if s > (mp.sqrt(a)+mp.sqrt(b))**2:
            # The two real roots enclose the region of negative argument.
            # Integrate log|s(x-r1)(x-r2)| by its elementary primitive.
            # The prescription D-i0 contributes +i pi times the root gap.
            gap = mp.sqrt((s-a-b)**2-4*a*b)
            lo, hi = (s+a-b-gap)/(2*s), (s+a-b+gap)/(2*s)
            primitive = lambda r: r*mp.log(r)+(1-r)*mp.log(1-r)
            fv = 2+mp.log(self.mu2/s)-primitive(lo)-primitive(hi)
            value = Terms(1, 0, fv+mp.j*mp.pi*(hi-lo))
            dlo, dhi = -lo*(1-lo)/gap, hi*(1-hi)/gap
            fd = -1/s-dlo*mp.log(lo/(1-lo))-dhi*mp.log(hi/(1-hi))
            d = Terms(finite=fd+mp.j*mp.pi*(dhi-dlo))
            diff = (value-self.bubble(mp.mpf(0), a, b).value)/s
            return Bubble(value, d, diff, (d-diff)/s)
        if s == (mp.sqrt(a)+mp.sqrt(b))**2:
            raise ValueError("B0 slope diverges at a massive pair threshold")
        # In this domain the parameter integrals and all needed derivatives
        # are real and nonsingular. The divided difference at zero uses
        # a derivative, with another factor 1/2 for its slope.
        def midpoint(x):
            return (1-x)*a+x*b
        def denominator(x):
            return midpoint(x)-s*x*(1-x)
        def ratio(x):
            return x*(1-x)/denominator(x)
        value = Terms(1, 0, mp.quad(lambda x: mp.log(self.mu2/denominator(x)), [0, 1]))
        d = Terms(finite=mp.quad(ratio, [0, 1]))
        if s == 0:
            return Bubble(value, d, d, Terms(finite=mp.quad(lambda x: ratio(x)**2, [0, 1])/2))
        diff = (value-self.bubble(mp.mpf(0), a, b).value)/s
        return Bubble(value, d, diff, (d-diff)/s)

    def sigma(self, channel, s, slope=False):
        """Transverse Sigma_T or scalar Sigma_h with the tadpole canceled."""
        s = mp.mpf(s)
        if not mp.isfinite(s):
            raise ValueError("Expected a real finite invariant")
        w,z,h = self.w,self.z,self.h
        c = w/z
        d = 1-c
        def local(value, derivative=0):
            return derivative if slope else value
        def B(a,b,u,v=0,t=0):
            # (u+v*s) B0(s,a,b) + t [B0(s,a,b)-B0(0,a,b)]/s
            q = self.bubble(s,a,b)
            if slope:
                return q.slope*(u+v*s) + q.value*v + q.difference_slope*t
            return q.value*(u+v*s) + q.difference*t

        def VH(v):
            # Vector and Higgs contribution common to WW and ZZ.
            return (B(v,h,2*h-10*v,-1,-(v-h)**2)
                    -local(2*v*self.log(v)+2*h*self.log(h))
                    -local(2*s/3,mp.mpf(2)/3))

        def HV(v):
            # Includes A0(v) = v (1 + Delta_UV + log(mu^2/v)).
            return (B(v,v,6*v+h*h/(2*v),-2)
                    +local((3*v+h/2)*(self.log(v)+1)-6*v))

        if channel == 'AA':
            value = local(4*w*self.log(w))-B(w,w,4*w,3)
        elif channel == 'AZ':
            value = (local((12*c-2)*w*self.log(w)-s/3,-mp.mpf(1)/3)
                     -B(w,w,(12*c+4)*w,9*c+mp.mpf('0.5')))/(3*mp.sqrt(c*d))
        elif channel == 'ZZ':
            pair = (B(w,w,(24*c*c+16*c-10)*w,18*c*c+2*c-mp.mpf('0.5'))
                    -local((24*c*c-8*c+2)*w*self.log(w))
                    +local(s,1)*((4*c-1)/3))
            value = -(2*pair+VH(z))/(12*d*c)
        elif channel == 'WW':
            photon = (B(w,0,2*w,5,-w*w)-local(2*w*self.log(w))
                      +local(s/3,mp.mpf(1)/3))
            pair = (B(w,z,(16*c+54-10/c)*w,40*c-1,-(8*c+1)*(w-z)**2)
                    -local((16*c+2)*(w*self.log(w)+z*self.log(z)))
                    +local(s,1)*(2*(4*c-1)/3))
            value = -photon*2/3-(pair+VH(w))/(12*d)
        elif channel == 'HH':
            scalar = B(h,h,3*h*h)+local(h*h*(self.log(h)+1))
            value = HV(w)/(2*d)+HV(z)/(4*d*c)+scalar*3/(8*d*w)
        else:
            raise ValueError("Unknown channel")
        return value*self.prefactor

    def counterterms(self):
        """On-shell constants, Eqs. (3.19), (3.32) and (3.35), HEPCAT AZ."""
        c = self.w/self.z
        res = {}
        for channel, m2 in [('WW',self.w), ('ZZ',self.z), ('HH',self.h)]:
            res['dM2_'+channel[0]] = self.sigma(channel, m2)
            res['dZ_'+channel] = -self.sigma(channel, m2, True)
        res['dZ_AA'] = -self.sigma('AA', 0, True)
        res['dZ_ZA'] = 2*self.sigma('AZ', 0)/self.z
        res['dZ_AZ'] = -2*self.sigma('AZ', self.z)/self.z
        res['de_over_e'] = (mp.sqrt((1-c)/c)*res['dZ_ZA']-res['dZ_AA'])/2
        res['dc_over_c'] = (res['dM2_W']/self.w-res['dM2_Z']/self.z)/2
        res['ds_over_s'] = -c/(1-c)*res['dc_over_c']
        res['dg_over_g'] = res['de_over_e']-res['ds_over_s']
        res['dgprime_over_gprime'] = res['de_over_e']-res['dc_over_c']
        res['dv_over_v'] = res['dM2_W']/(2*self.w)-res['dg_over_g']
        return {k: Terms(v.uv,v.ir,mp.re(v.finite)) for k,v in res.items()}

    def samples(self, timelike=None):
        for key, m2 in [('AA',0), ('AZ',self.z), ('ZZ',self.z),
                        ('WW',self.w), ('HH',self.h)]:
            points = [-self.z, mp.mpf('0'), m2] if timelike is None else [mp.mpf(timelike)**2]
            for s in dict.fromkeys(points):
                yield key,s,self.sigma(key,s),self.sigma(key,s,True)


def fields(x):
    return [mp.nstr(c,20) for c in [x.uv,x.ir,mp.re(x.finite),mp.im(x.finite)]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mz', default='91.188')
    parser.add_argument('--mw', default='80.41900244575616')
    parser.add_argument('--mh', default='125')
    parser.add_argument('--mu')
    parser.add_argument('--alpha-inv', default='132.507')
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--counterterms", action="store_true")
    output.add_argument("--timelike", metavar="E", help="use s=E^2 with E in GeV")
    args = vars(parser.parse_args())
    counterterms = args.pop("counterterms")
    timelike = args.pop("timelike")
    mp.mp.dps=55
    model = Bosons(**args)
    writer = csv.writer(sys.stdout,lineterminator='\n')
    if counterterms:
        writer.writerow(['name','uv','ir','finite','imag'])
        for key,x in model.counterterms().items():
            writer.writerow([key,*fields(x)])
        return
    writer.writerow(['channel','s','uv','ir','finite','imag','duv','dir','dfinite','dimag'])
    for key,s,value,derivative in model.samples(timelike):
        writer.writerow([key,mp.nstr(s,25),*fields(value),*fields(derivative)])


if __name__ == '__main__':
    main()
