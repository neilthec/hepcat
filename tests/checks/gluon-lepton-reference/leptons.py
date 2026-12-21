#!/usr/bin/env python3
"""Independent massive-quark loops for gg to lepton pairs, model 1."""
import argparse
import csv
from itertools import product
from pathlib import Path

import mpmath as mp
import sympy as sp


def verify_traces():
    x,y,E,m = sp.symbols('x y E m',real=True)
    one = sp.eye(2)
    X,Y,Z = sp.Matrix([[0,1],[1,0]]),sp.Matrix([[0,-sp.I],[sp.I,0]]),sp.diag(1,-1)
    p,q = E*(one-Z),E*(one+Z)
    k = x*p-y*q
    s = 4*E**2
    D = m**2-s*x*y

    def spin(g,h,t,l):
        """Two chiral traces. t is the chosen neutral component."""
        a,b,c = k-p+l,k+l,k+q+l
        scalar = axial = vector = pseudo = 0

        def link(A,L,R):
            return A*L+m*R,m*L+A.adjugate()*R

        for L,R in ((one,sp.zeros(2)),(sp.zeros(2),one)):
            L1,R1 = link(a,L,R)
            L1,R1 = link(b,g*L1,g.adjugate()*R1)
            L1,R1 = link(c,h*L1,h.adjugate()*R1)
            scalar += sp.trace(L*R1+R*L1)
            pseudo += sp.trace(L*R1-R*L1)
            axial += sp.trace(L*t*L1-R*t.adjugate()*R1)
            vector += sp.trace(L*t*L1+R*t.adjugate()*R1)
        return list(map(sp.expand,(scalar,pseudo,axial,vector)))

    def exact(a,b):
        if sp.expand(a-b)!=0:
            raise ArithmeticError((a,b))

    xx = spin(X,X,one,sp.zeros(2))
    cross = spin(q,p,one,sp.zeros(2))
    xy = spin(X,Y,one,sp.zeros(2))
    yx = spin(Y,X,one,sp.zeros(2))
    # Remove the metric-only tensor by the gluon Ward identity.
    exact(xx[0]+cross[0]/(2*E**2),2*s*m*(1-4*x*y))
    exact(xy[0],0)
    exact(xx[1],0)
    exact(xx[2],0)
    exact(xy[1],2*sp.I*s*m)
    exact(yx[1]+xy[1],0)
    exact(yx[2]+xy[2],0)
    exact(xy[2],4*sp.I*E*(2-x-y)*(m**2+s*x*y))
    for t in (X,Y):
        exact(spin(X,Y,t,sp.zeros(2))[2],0)
    axial_z = spin(X,Y,Z,sp.zeros(2))[2]
    exact(axial_z,4*sp.I*E*(x-y)*(m**2+s*x*y))

    def angular(t):
        # Averaged coefficient of l². Odd terms integrate to zero.
        lam = sp.symbols('lam')
        return sum(sign*spin(X,Y,t,lam*axis)[2].coeff(lam,2)/4
                   for axis,sign in zip((one,X,Y,Z),(1,-1,-1,-1)))

    exact(angular(one),2*sp.I*E*(3*x+3*y-2))
    z = angular(Z)
    exact(z+z.subs({x:y,y:x},simultaneous=True),0)
    # The two vector-current orientations cancel under k -> -k.
    ell = sp.symbols('ell')
    l = ell*(one+X+2*Y-Z)
    for t in (one,X,Y,Z):
        lhs = spin(X,Y,t,l)
        # Interchange p and q by a pi rotation around the x axis.
        rhs = spin(-Y,X,X*t*X,-X*l*X)
        for j,parity in enumerate((1,1,1,-1)):
            exact(lhs[j],parity*rhs[j].subs({x:y,y:x},simultaneous=True))

    S = x+y
    exact(sp.diff(x*(S-1),x)+sp.diff(y*(S-1),y),3*S-2)
    exact((2-S)*(m*m+s*x*y)+2*s*x*y*(S-1),2*m*m-S*D)


def check(a,b,label):
    if not mp.almosteq(a,b,rel_eps=mp.mpf('1e-25'),abs_eps=mp.mpf('1e-39')):
        raise ArithmeticError((label,a,b))


def loop(s,m):
    """Scalar and axial-time projections. Integrate y analytically, then x."""
    r = s/m**2
    edges = [0,mp.mpf('.5')]
    if r==4:
        raise ValueError("Unexpected exact quark threshold")
    if r>4:
        t = 2/(r*(1+mp.sqrt(1-4/r)))
        edges.insert(1,t)

    def moments(x):
        L = 1-x
        z = r*x*L
        if z==1:
            return 0,0
        log = mp.log1p(-z) if z<1 else mp.log(z-1)-mp.j*mp.pi
        U = -L*log/z if z else L
        if z<mp.mpf('1e-12'):
            T = L**2*sum(z**n/(n+2) for n in range(5))
        else:
            T = L**2*(-log-z)/z**2
        # U,T are the integrals of 1,y over 1-rxy-i0. The integrals
        # of log and y log follow by integration by parts.
        J = L*log+U-L
        K = (L**2*log+T-L**2/2)/2
        scalar = U-4*x*T
        axial = (2-x)*(2*U-L)-2*T+L**2/2+(3*x-2)*J+3*K
        return scalar,axial

    def folded(x):
        h,g = moments(x)
        j,k = moments(1-x)
        # Fold y in [0,1-x]. The two channels share branch points.
        return h+j,g+k

    H,A = (mp.quad(lambda x: folded(x)[n],edges) for n in range(2))
    # Independent check of both cut components. The mass-independent
    # axial surface term cancels separately in each complete doublet.
    if r<4:
        R = mp.asin(mp.sqrt(r)/2)**2
    else:
        R = -(mp.acosh(mp.sqrt(r)/2)-mp.j*mp.pi/2)**2
    I = 2*R/r
    check(H,I*(1-4/r)+2/r,'scalar')
    check(A,2*I-mp.mpf(1)/3,'axial')
    return H,A


def spinors(m,E,cosine):
    c,d = mp.sqrt((1+cosine)/2),mp.sqrt((1-cosine)/2)
    p = mp.sqrt(E**2-m*m)
    u = mp.sqrt(E+p)
    v = m/u
    for h,j in product((-1,1),repeat=2):
        a = mp.matrix([c,d]) if h==1 else mp.matrix([-d,c])
        b = mp.matrix([c,d]) if j==1 else mp.matrix([-d,c])
        L,R = (v*a,u*a) if h==1 else (u*a,v*a)
        A,B = (u*b,-v*b) if j==1 else (v*b,-u*b)
        scalar = (L.T*B+R.T*A)[0]
        axial = (L.T*A-R.T*B)[0]
        check(scalar,2*p*h*int(h==j),'scalar spin')
        check(axial,2*m*int(h==j),'axial spin')
        yield h,j,scalar,axial


def output(folder):
    verify_traces()
    mp.mp.dps = 55
    root = Path(__file__).resolve().parents[3]
    model = {key.strip():mp.mpf(value) for key,value,*_ in
             (line.split('|') for line in (root/'models/vars1.mdl').read_text().splitlines()[3:]
              if '|' in line)}
    mw,sw,mh,e,gs = (model[k] for k in ('MW','SW','Mh','EE','GG'))
    mz = mw/mp.sqrt(1-sw**2)
    v = 2*mw*sw/e
    a = gs**2/(16*mp.pi**2)
    T = mp.mpf('.5')
    rows = []

    def digits(*values):
        return [mp.nstr(mp.chop(w,tol=mp.mpf("1e-42")),23) for w in values]

    pairs = (('u','d'),('c','s'),('t','b'))
    for energy,z in ((110,'.3'),(250,'-.4'),(500,'.27')):
        s = mp.mpf(energy)**2
        E = mp.mpf(energy)/2
        H,Z = 0,0
        for up,down in pairs:
            u = model['Mtp' if up=='t' else 'M'+up]
            d = model['M'+down]
            S1,A1 = loop(s,u)
            S2,A2 = loop(s,d)
            H += S1+S2
            Z += (A1-A2)/2
        scalar = 4*T*a*s*H/v
        time = 8*mp.j*E*T*a*mz*Z/v
        for field in ('e','m','l','ne','nm','nl'):
            neutral = field.startswith('n')
            mass = 0 if neutral else model['M'+field]
            t3 = mp.mpf('.5') if neutral else mp.mpf('-.5')
            for j,k in product("xy",repeat=2):
                sign = int(j=='x' and k=='y')-int(j=='y' and k=='x')
                for h,r,B,A in spinors(mass,E,mp.mpf(z)):
                    # Real physical incoming axes. Longitudinal Z exchange
                    # includes (1-s/MZ^2)/(s-MZ^2) with its vector sign.
                    higgs = scalar*mass/v*B/(s-mh*mh)*int(j==k)
                    weak = time*(mz/v)*t3*A/(mz*mz)*sign
                    values = [higgs,weak,higgs+weak]
                    if not all(map(mp.isfinite,values)):
                        raise ValueError("Invalid loop coefficient")
                    parts = digits(*(f(u) for u in values for f in (mp.re,mp.im)))
                    rows.append([field,energy,z,*digits(mz),j,k,h,r,*parts])
    with (folder/'reference.csv').open('w') as stream:
        table = csv.writer(stream,lineterminator='\n')
        table.writerow('field energy cosine mu p1 p2 h3 h4 h_re h_im z_re z_im re im'.split())
        table.writerows(rows)
    print(len(rows),"signed amplitudes")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    output(parser.parse_args().output)
