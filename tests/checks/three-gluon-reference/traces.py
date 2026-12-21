#!/usr/bin/env python3
"""Strict-null background vertex, two-spinor Feynman validation. All legs incoming."""
import argparse
import csv
from itertools import permutations, product
from math import factorial
from pathlib import Path

import mpmath as mp
import sympy as sp

root = Path(__file__).resolve().parents[3]
mp.mp.dps = 64
R = mp.mpf
model = {key.strip(): R(value) for key,value,*_ in
         (row.split('|') for row in (root/'models/vars1.mdl').read_text().splitlines()[3:]
          if '|' in row)}
g = model['GG']
mz = model['MW']/mp.sqrt(1-model['SW']**2)
masses = {f:model['Mtp' if f=='t' else 'M'+f] for f in 'udcsbt'}
a = g*g/(16*mp.pi**2)
CA,TR = R(3),R(1)/2


def check(u,v,name):
    if not mp.almosteq(u,v,rel_eps=R("1e-50"),abs_eps=R("1e-50")):
        raise ArithmeticError((name,u,v))


def algebra():
    """Two-component trace identities at general null momenta."""
    x,y,eps = sp.symbols("x y eps")
    A,B,C = sp.symbols("A B C")  # e1.p2, e2.p3, e3.p1
    U,V,W = sp.symbols("U V W")  # e2.e3, e3.e1, e1.e2
    Y,F = 2*(A*U+B*V+C*W),2*A*B*C
    # Rows 0,1,2 are external polarizations. Rows 3,4,5 represent
    # k+p1, k-p3, k respectively, evaluated at k=y*p3-x*p1.
    p1,p3 = sp.Matrix([0,-B,C]),sp.Matrix([-A,B,0])
    v = y*p3-x*p1
    table = sp.Matrix([[0,W,V],[W,0,U],[V,U,0]])
    mixed = (v+p1).row_join(v-p3).row_join(v)
    table = table.row_join(mixed).col_join(mixed.T.row_join(sp.zeros(3)))

    def trace(row):
        # P bar(Q)+Q bar(P)=2(P.Q). The odd chiral parts cancel.
        if not row:
            return 4
        return sum((-1)**(j+1)*table[row[0],row[j]]*trace(row[1:j]+row[j+1:])
                   for j in range(1,len(row)))

    def simplex(poly):
        return sum(c*factorial(j)*factorial(k)/factorial(j+k+2)
                   for (j,k),c in sp.Poly(poly,x,y).terms())

    def exact(u,v):
        if sp.simplify(u-v)!=0:
            raise ArithmeticError((u,v))

    lin = simplex(trace([0,3,1,2])+trace([0,1,4,2])+trace([0,1,2,5]))
    cub = simplex(trace([0,3,1,4,2,5]))
    exact(lin,-4*Y/3)
    exact(cub,-F/15)
    D = 4-2*eps
    # D-dependent orbital trace and the two-mass term multiply lin.
    local = 2*(2-D)/D*(1/eps-sp.Rational(1,2))-1
    exact(local+1/eps,0)

    # Background-vector triangle plus its ghost. Only the two powers
    # of the angular momentum in the orbital product give a log.
    triangle = -2*2*simplex(2*(v[0]*U+(v+p1)[1]*V+(v-p3)[2]*W))
    # Three placements of the two-background contact.
    contact = -8*((C*W+B*V)+(A*U+C*W)+(B*V+A*U))
    exact(triangle,2*Y/3)
    exact(contact,-8*Y)
    exact((triangle+contact)/2,-11*Y/3)
    return R(str(sp.cancel(-(triangle+contact)*3/(2*Y))))*CA/3


def color():
    """Check the difference of the two oriented SU(3) traces."""
    T = []
    for j,k in ((0,1),(0,2),(1,2)):
        X,Y = sp.zeros(3),sp.zeros(3)
        X[j,k] = X[k,j] = sp.Rational(1,2)
        Y[j,k],Y[k,j] = -sp.I/2,sp.I/2
        T.extend((X,Y))
    T.extend((sp.diag(1,-1,0)/2,sp.diag(1,1,-2)/(2*sp.sqrt(3))))
    weight = 0
    for x,y in product(T,repeat=2):
        if sp.trace(x*y)!=(sp.Rational(1,2) if x==y else 0):
            raise ArithmeticError("Unexpected trace normalization")
        for z in T:
            f = sp.trace(x*y*z-x*z*y)*2/sp.I
            weight += f*f
    check(weight,8*CA,"adjoint Casimir")


def bracket(p,q):
    return p[0]*q[1]-p[1]*q[0]


def dyad(p,q):
    return mp.matrix(p)*mp.matrix(q).T


def bar(P):
    return mp.matrix([[P[1,1],-P[0,1]],[-P[1,0],P[0,0]]])


def trace(P):
    return P[0,0]+P[1,1]


def dot(P,Q):
    return trace(P*bar(Q))/2


def chain(*items):
    """Direct two-component matrix product, independent of the reduction."""
    first,second = mp.eye(2),mp.eye(2)
    for j,P in enumerate(items):
        Q = bar(P)
        first = first*(P if j%2==0 else Q)
        second = second*(Q if j%2==0 else P)
    return trace(first)+trace(second)


def triangle(P,E):
    # Exact cubic integration rule for the simplex.
    p,_,r = P
    u,v,w = E
    one = R(1)
    points = [(one/3,one/3,-27),(one/5,one/5,25),(3*one/5,one/5,25),(one/5,3*one/5,25)]
    linear,cubic = 0,0
    for x,y,weight in points:
        k = y*r-x*p
        X,Y,Z = k+p,k-r,k
        linear += weight*(chain(u,X,v,w)+chain(u,v,Y,w)+chain(u,v,w,Z))
        cubic += weight*chain(u,X,v,Y,w,Z)
    return linear/96,cubic/96


def amplitudes(P,E):
    linear,cubic = triangle(P,E)
    p,q,r = P
    u,v,w = E
    tree = dot(u,v)*dot(p-q,w)+dot(v,w)*dot(q-r,u)+dot(w,u)*dot(r-p,v)
    F = 2*dot(u,q)*dot(v,r)*dot(w,p)
    check(linear,-4*tree/3,"trace with two masses")
    check(cubic,-F/15,"trace with three momenta")
    return tree,linear,cubic


def branch(name):
    z = 2+mp.j
    scales = [R(1),R(2),1+mp.j]
    left = [s*mp.matrix([1,0]) for s in scales]
    right = [v/s for v,s in zip(map(mp.matrix,([1,0],[0,z],[-1,-z])),scales)]
    plus = name=='square'
    P = [dyad(a,b) for a,b in zip(left,right)]
    if not plus:
        left,right = right,left
        P = [p.T for p in P]
    check(mp.norm(sum(P,mp.zeros(2))),0,"momentum conservation")
    for p,q in product(P,repeat=2):
        check(dot(p,q),0,"null pair")
    brackets = [bracket(right[k-1],right[k]) if plus else bracket(left[k-1],left[k])
                for k in range(3)]
    refs = [mp.matrix([1,2]),mp.matrix([2,-1]),mp.matrix([1,mp.j])]
    unit = mp.sqrt(2)
    for hs in product((-1,1),repeat=3):
        E = []
        for a,b,r,h in zip(left,right,refs,hs):
            e = unit*(dyad(r,b)/bracket(r,a) if h==1 else dyad(a,r)/bracket(r,b))
            check(dot(e,e),0,"null polarization")
            E.append(e)
        for p,e in zip(P,E):
            check(dot(p,e),0,"transversality")
        controls = amplitudes(P,E)
        for order in permutations(range(3)):
            if order==(0,1,2):
                continue
            sign = 1 if (order[1]-order[0])%3==1 else -1
            probe = amplitudes([P[k] for k in order],[E[k] for k in order])
            for actual,value in zip(probe,controls):
                check(actual,sign*value,"color reversal or cyclicity")
        for index in range(3):
            Ward = E.copy()
            Ward[index] = P[index]
            for item in amplitudes(P,Ward):
                check(item,0,"longitudinal replacement")
        tree,linear,cubic = controls
        match = [h==(1 if plus else -1) for h in hs]
        expected = 0
        if sum(match)==2:
            k = match.index(False)
            expected = unit*brackets[k-1]**3/(brackets[k]*brackets[(k+1)%3])
        F = mp.fprod(brackets)/unit if all(match) else 0
        check(tree,expected,"mixed-helicity tree")
        check(-15*cubic,F,"all-like product")
        yield hs,tree,linear,cubic


def fields(values):
    return [mp.nstr(mp.chop(x,tol=R("1e-44")),24) for x in values]


def split(*values):
    return fields([part(z) for z in values for part in (mp.re,mp.im)])


def main(folder):
    color()
    b = algebra()
    h = 4*TR*len(masses)/3
    points = {name:list(branch(name)) for name in ('square','angle')}
    rows,flavors = [],[]
    for mu in (mz,2*mz):
        logs = {f:mp.log((mu/m)**2) for f,m in masses.items()}
        H = 4*TR*sum(logs.values())/3
        for f,m in masses.items():
            if m<=0:
                raise ValueError("A massless quark cannot use this expansion")
            kinetic = a*TR*4/3
            same = g*a*TR/(15*mp.sqrt(2)*m*m)
            flavors.append([f,*fields((mu,m,kinetic,kinetic*logs[f],same))])
        for name,grid in points.items():
            for hs,Y,A,B in grid:
                born = g*Y
                proper_uv = -a*b*born-g*a*TR*A*len(masses)
                proper_ir = a*b*born
                proper = -g*a*TR*sum(A*logs[f]+B/m**2 for f,m in masses.items())

                # Residues from the same background two-point condition.
                # The MSbar coupling has six active flavors.
                dZ = (a*(b-h),-a*b,-a*H)
                dg = -a*(b-h)/2
                uv = proper_uv+born*(3*dZ[0]/2+dg)
                ir = proper_ir+born*3*dZ[1]/2
                finite = proper+born*3*dZ[2]/2
                check(uv,0,"UV cancellation")
                check(ir,-a*b*born/2,"remaining soft pole")
                check(finite,-a*H*born/2-g*a*TR*B*sum(1/m**2 for m in masses.values()),
                      "threshold shifts")
                rows.append([name,*fields([mu]),*hs,*split(born,proper_uv,proper_ir,proper,uv,ir,finite)])
    for file,header,data in (
            ("flavors.csv","field mu mass kinetic_uv kinetic all",flavors),
            ("reference.csv","branch mu h1 h2 h3 born_re born_im proper_uv_re proper_uv_im "
             "proper_ir_re proper_ir_im proper_re proper_im uv_re uv_im ir_re ir_im re im",rows)):
        with (folder/file).open("w") as stream:
            writer = csv.writer(stream,lineterminator='\n')
            writer.writerow(header.split())
            writer.writerows(data)
    print(len(flavors),"flavor rows and",len(rows),"fixed-helicity rows")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    main(parser.parse_args().folder)
