#!/usr/bin/env python3
"""External color-current test at zero transfer. Model 1, two real scales."""
import csv
from pathlib import Path
import sys

import mpmath as mp
import sympy as sp

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'static-magnetic-reference'))
import moments as ew

R = mp.mpf
CA,CF = R(3),R(4)/3
C = 1/(16*mp.pi**2)
g2 = ew.GS**2
gs_loop = C*g2


def projections(u,eps):
    """Two-component color-current projections to first order in q."""
    q, y = sp.symbols("q y")
    D = 4-2*eps
    one = sp.eye(2)
    X = sp.Matrix([[0,1],[1,0]])
    Y = sp.Matrix([[0,-sp.I],[sp.I,0]])
    Z = sp.diag(1,-1)
    S = [one,X,Y,Z]
    T = [one,-X,-Y,-Z]
    # m=1, p=(1,0,0,-q/2), p'=(1,0,0,q/2)
    L,R = one+q*Z/4,one-q*Z/4
    l,r = R,L
    k = [u,0,0,-q*(u/2+y)]
    v = [1-u,0,0,q*(u/2+y-sp.Rational(1,2))]
    U,V = v[0]*one-v[3]*Z,v[0]*one+v[3]*Z
    def N(b,a):
        return l*T[b]*(U*T[a]*L+S[a]*R)+r*S[b]*(V*S[a]*R+T[a]*L)
    traced = (2-D)*(l*V*L+r*U*R)+D*(l*R+r*L)

    # With two internal quarks, u is their combined weight. The
    # second momentum differs from the first by (0,0,0,q).
    def abelian(mu):
        total = sp.zeros(2)
        for a,eta in enumerate([1,-1,-1,-1]):
            A = U*T[a]*L + S[a]*R
            B = V*S[a]*R + T[a]*L
            total += eta*(l*T[a]*((U-q*Z)*T[mu]*A+S[mu]*B)+
                          r*S[a]*((V+q*Z)*S[mu]*B+T[mu]*A))
        return total

    def adjoint(mu):
        return 2*k[mu]*traced+2*q*(N(mu,3)-N(3,mu))

    def project(current):
        charge = sp.expand(current(0)[0,0]).coeff(q,0)/2
        magnetic = sp.expand(current(1)[0,1]).coeff(q,1)
        return sp.factor(charge),sp.factor(magnetic-charge)

    # At fixed n=4 for the Abelian F2 projection the integrand is
    # integrable at u=0. For the adjoint retain D through integration.
    bare,pauli = project(abelian)
    vector,moment = project(adjoint)
    assert sp.expand(bare-(4-4*u-2*u**2))==0
    assert sp.expand(pauli+4*u*(1-u))==0
    assert sp.expand(vector-2*u*(2+(D-2)*u))==0
    assert sp.expand(moment-4*u*(1-(1-eps)*u))==0
    return bare,pauli,vector,moment


def gluons():
    """Feynman parameter integrations. Separate the two endpoint origins."""
    u,eps = sp.symbols('u eps')
    D = 4-2*eps
    bare,pauli,vector,moment = projections(u,eps)

    def integrate(poly,power):
        # Integrate u^(power-2 eps). The n+power=-1 endpoint is soft.
        series = sp.Poly(poly,u)
        return sum(series.nth(n)/(n+power+1-2*eps)
                   for n in range(series.degree()+1))

    def expand(value):
        p = sp.limit(eps*value,eps,0)
        c = sp.limit(value-p/eps,eps,0)
        return p,c

    # Squared angular momentum term. Its UV pole cancels in F2.
    a_uv = (D-2)**2/(2*eps)*integrate(u,0)
    a_ir = -integrate(u*bare,-2)
    n_uv = (D-2)/eps*integrate(1-u,0)
    n_ir = -integrate((1-u)*vector,-2)
    a_mag = -integrate(u*pauli,-2)
    n_mag = -integrate((1-u)*moment,-2)
    terms = [expand(v) for v in (a_uv,a_ir,n_uv,n_ir,a_mag,n_mag)]
    assert terms==[(1,-1),(2,5),(1,2),(2,2),(0,2),(2,6)]
    return [tuple(map(int,pair)) for pair in terms]


def massless(m,mu):
    """Proper charge from the derivative of the pole graph, one vector."""
    L = mp.log((mu/m)**2)
    # B=Delta_UV+L+2, Q=(Delta_UV+L+3)/2 and
    # m^2 B'=-(Delta_IR+L+2)/2. Keep the D-4 times pole term.
    q = (L+3)/2
    db = -(L+2)/2
    return 2*q-1-2-4*db


def weak(m,n,charge,mu):
    """Bare F1 from a zero-energy insertion on each color-preserving line."""
    s = m*m
    sw,cw,e = ew.SW,ew.CW,ew.E
    t3 = mp.sign(charge)/2
    uv,finite = R(0),R(0)
    for name,f,M,left,right in (
            ('W',n,ew.W,e/(mp.sqrt(2)*sw),0),
            ('Z',m,ew.Z,e*(t3-charge*sw**2)/(sw*cw),-e*charge*sw/cw),
            ('h',m,ew.H,m/ew.VEV,m/ew.VEV)):
        a,b = f*f,M*M
        crossed = m>f+M
        if m==f+M:
            raise ArithmeticError("At the branch point the residue is undefined")

        def path(x):
            if crossed:
                slope = b-a-s+2*s*x
                z = x-mp.j*x*(1-x)*slope/(2*s)
                dz = 1-mp.j*((1-2*x)*slope/(2*s)+x*(1-x))
                return z,dz
            return x,1

        # Derivative d/dE of E(gL²+gR²)V(E²)/2 + f gL gR S(E²).
        # B = int K, Q = int z K. Differentiate before taking the integral.
        coeff = (left**2+right**2)/2
        mass = left*right*f

        def term(x,pole):
            z,dz = path(x)
            D = a*(1-z)+b*z-s*z*(1-z)
            B = 1 if pole else mp.log(mu**2/D)
            Bp = 0 if pole else z*(1-z)/D
            A = a if pole else a*(1+mp.log(mu**2/a))
            if name=='h':
                v,dv,ds = -z*B,-z*Bp,-Bp
            else:
                # Unitary vector sum. The finite 2z comes from (2-D) Q.
                v = (1-2*z-(s-a)*(1-z)/b)*B+A/b+(0 if pole else 2*z)
                dv = (1-2*z-(s-a)*(1-z)/b)*Bp-(1-z)*B/b
                ds = 3*Bp
            return -dz*(coeff*(v+2*s*dv)+2*m*mass*ds)

        # The UV integrand is polynomial, including on the deformed path.
        analytic_uv = coeff/2 if name=='h' else coeff*3*(s-a)/(2*b)
        numeric_uv = mp.quad(lambda x: term(x,True), [0,1])
        if abs(numeric_uv-analytic_uv)>R("1e-47"):
            raise ArithmeticError((name,analytic_uv,numeric_uv))
        uv += analytic_uv
        edges = [0,1]
        if crossed:
            r,t = ((s+a-b+j*mp.sqrt((s-a-b)**2-4*a*b))/(2*s) for j in (-1,1))
            edges = [0,r,(r+t)/2,t,1]
        finite += mp.quad(lambda x: term(x,False),edges)
    return C*uv,C*finite


def evaluate(field,m,n,charge,partner,scale,kernels):
    mu = scale*ew.Z
    L = mp.log((mu/m)**2)
    # The exchanged bosons are color singlets. The external gluon has
    # exactly one allowed attachment in the W loop, to the partner.
    data = ew.evaluate(field,m,n,charge,partner)
    photon,higgs,z = data[3],data[5],data[6]
    W = (data[7]+mp.j*data[8])*charge/partner
    r,p = (m/ew.W)**2,(n/ew.W)**2
    direct = C*r*ew.E**2/(2*ew.SW**2)*ew.closed_charged(r,p,0)
    ew.check(W,direct,field+' W')

    (uv_a,v_a),(ir_a,d_a),(uv,v),(ir,d),(_,b_a),(soft,b) = kernels
    ab = gs_loop*(CF-CA/2)
    na = gs_loop*CA/2
    f2a = ab*b_a
    f2n = na*(b+soft*L)
    ew.check(f2a+f2n,gs_loop*(2*CF+CA*(2+L)),field+' finite F2')
    f1u = ab*uv_a+na*uv
    f1i = ab*ir_a+na*ir
    f1f = ab*(v_a+d_a+(uv_a+ir_a)*L)+na*(v+d+(uv+ir)*L)
    for k,v in zip((f1u,f1i,f1f),(1,2,4+3*L)):
        ew.check(k,v*gs_loop*CF,field+' F1')
    q = C*(ew.E*charge)**2
    U,F = weak(m,n,charge,mu)
    F += q*massless(m,mu)
    if (field=='t') != bool(F.imag) or (field=='t') != bool(W.imag):
        raise ArithmeticError("Unexpected open cuts")
    return [mu,photon,z,higgs,W.real,W.imag,f2a,na*soft,f2n,
            f1u,f1i,f1f,U+q,2*q,F.real,F.imag]


def main():
    table = csv.writer(sys.stdout,lineterminator='\n')
    table.writerow(("field mu A Z h W_re W_im abelian nonabelian_ir nonabelian "
                    "f1_qcd_uv f1_qcd_ir f1_qcd f1_ew_uv f1_ew_ir f1_ew_re f1_ew_im").split())
    coeffs = gluons()
    for field,*args in ew.species():
        if field in ('e','m','l'):
            continue
        previous = None
        for scale in (1,2):
            values = evaluate(field,*args,scale,coeffs)
            if previous:
                for idx in (8,11,14):
                    slope = previous[7] if idx==8 else previous[idx-2]+previous[idx-1]
                    ew.check(values[idx]-previous[idx],mp.log(4)*slope,field+' scale')
                for idx in (1,2,3,4,5,6,7,9,10,12,13,15):
                    ew.check(values[idx],previous[idx],field+' constant')
            previous = values
            table.writerow([field,*[mp.nstr(x,23) for x in values]])


if __name__=="__main__":
    main()
