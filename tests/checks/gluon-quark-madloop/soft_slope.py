#!/usr/bin/env python3
"""Check the mixed massless-massive soft integral directly in angle space.

Each calculation is per unit dipole weight. The test turns off the
separate beam contribution and sets 2E_cut = mu. No amplitude is fitted.
"""
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import sm_gluon_reference


class Dipole:
    nodes, gw = np.polynomial.legendre.leggauss(192)

    @staticmethod
    def weights(data, row, sector):
        yield 0,2,1.


def projected(boost, cosine):
    a = math.sqrt(boost**2-1)
    E = [1.,0.,boost,0.]
    p = np.array([[0.,0.,1.], [0.,0.,0.],
                  [a*math.sqrt(1-cosine*cosine),0.,a*cosine], [0.,0.,0.]])
    data = dict(model=dict(scale=1.,alpha_s=math.pi),masses=[0.,0.,1.,0.],
                energy_GeV=2.,maximum_radiated_fraction=.5,legs=[])
    row = dict(born=1.,qcd_double=-.5)
    return sm_gluon_reference.integrated(data,row,E,p,Dipole)


def angular(boost, cosine):
    # Let y=(1-cos(theta))/2 relative to the lightlike leg. The massive
    # denominator at fixed y is a-b cos(phi). The standard azimuthal
    # average gives 1/j. Its slope includes -2 log(2|sin(phi)|).
    g,c = mp.mpf(boost),mp.mpf(cosine)
    p = mp.sqrt(g*g-1)
    d = g-c*p
    linear = 4*p*(d*c-p*(1-c*c))

    def terms(y):
        a = d+2*y*p*c
        b2 = 4*p*p*(1-c*c)*y*(1-y)
        j = mp.sqrt(a*a-b2)
        # Remove the beam pole 1/y before the remaining integration.
        w = -(linear+4*p*p*y)/(j*(j+d))-a/j**3
        # Sum the Fourier series of log(2|sin(phi)|), then differentiate
        # once in a for the squared massive denominator.
        r = b2/(a+j)**2
        slope = (d/(y*j)-a/j**3)*mp.log1p(-r)+2*r/(1-r)/j**2
        return w, w*mp.log(y*(1-y))/2+slope

    x = (1-c)/2
    points = [0,x/2,x,(1+x)/2,1]
    pole,slope = [mp.quad(lambda y: terms(y)[i],points) for i in (0,1)]
    return -pole/2,slope-mp.pi**2/12


if __name__=='__main__':
    with mp.workdps(40):
        for boost,cosine in [(2.,.3),(10.,-.3),(43.,.8),(1.01,-.9),(1.0001,.7),(1.e5,.6)]:
            expected = angular(boost,cosine)
            actual = projected(boost,cosine)
            error = max(abs(float(a)-b) for a,b in zip(expected,actual))
            print(boost,cosine,'max absolute deviation',error)
            if not error<1.e-9:
                raise ArithmeticError('Mixed soft dipole failed the angular integral')
