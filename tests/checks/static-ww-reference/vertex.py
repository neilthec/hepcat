#!/usr/bin/env python3
"""Independent Feynman check of static electromagnetic W moments."""
import argparse
import csv
from itertools import product
from math import factorial, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"closed-hvv-reference"))
import hvv
from parameters import moments

ref, out, ew, ch = hvv.ref, hvv.out, hvv.ew, hvv.ch
M,W = ref.mw,ref.w
slots = ["".join(s) for s in product("tzK","xyz","xyz")]
units = [tuple(map(int,row)) for row in np.eye(5)]
zero = (0,)*5


def frame(k,D):
    """Return dimensionless crossed momenta and analytic dual polarizations."""
    t,x,y,z = np.eye(D)[:4]
    K = k*(x+1j*y)
    p,q,r = t,t+K,-t
    metric = np.array([1.]+[-1.]*(D-1))
    basis = dict(x=x,y=y,z=z,t=t,K=K)
    U,X,Y = [np.stack([basis[s[i]] for s in slots]) for i in range(3)]
    X = X+((X@K)[:,None])*(t+K/2)
    for v,a in zip([U,X,Y],[K,q,r]):
        np.testing.assert_allclose((v*metric)@a,0.,atol=1.e-14)
    return q,r,K,U,X,Y,metric


def tree(k):
    q,r,_,U,X,Y,metric = frame(k,4)
    J = ((q-r)*np.sum(X*Y*metric,axis=1)[:,None] +
         2*Y*((X*metric)@r)[:,None] - 2*X*((Y*metric)@q)[:,None])
    return M*ref.e*np.sum(U*J*metric,axis=1)


def multiply(A,B):
    C = {}
    for i,a in A.items():
        for j,b in B.items():
            key = tuple(x+y for x,y in zip(i,j))
            if key in C:
                C[key] += a@b
            else:
                C[key] = a@b
    return C


def projector(field,P,metric):
    diag = -np.diag(metric)
    if field=="h":
        return {zero:np.ones((1,1))}
    if field=="A":
        return {zero:diag}
    k = dict(zip([zero,*units],P))
    result = multiply({i:u[:,None] for i,u in k.items()},
                      {i:u[None,:]/out.mass2[field] for i,u in k.items()})
    result[zero] += diag
    return result


def contraction(k,i,links,shifts,D):
    """Loop powers in each of four spacetime coordinates and one radial direction."""
    q,r,K,U,X,Y,metric = frame(k,D)
    external = U,X,Y
    labels = "A-+"
    edges = [M*np.vstack([shift,*np.eye(D)[:5]]) for shift in shifts]
    P = [projector(x,p,metric) for x,p in zip(links,edges)]

    def cubic(index,left,right):
        kind = [labels[index],out.opposite[links[left]],links[right]]
        a,b = edges[left],edges[right]
        L,R = a-b,-a
        np.testing.assert_allclose(L[0],M*[-K,q,r][index],atol=1.e-13)
        result = {}
        # The cubic rule accepts three independent linear powers per call.
        for ix in ([0,1,2,3],[0,4,5]):
            part = out.cubic(kind,(L[ix],R[ix],b[ix]),external[index],metric)
            for v,key in zip(ix,out.powers):
                if key in part:
                    result[units[v-1] if v else zero] = part[key]
        return result

    if i is None:
        chain = [P[0], cubic(2,0,2), P[2], cubic(0,2,1), P[1], cubic(1,1,0)]
        sign = -1
    else:
        j,l = (n for n in range(3) if n!=i)
        kind = [labels[j],labels[l],out.opposite[links[0]],links[1]]
        quartic = out.quartic(kind,external[j],external[l],metric)
        chain = [P[0],{zero:quartic[out.zero]},P[1],cubic(i,1,0)]
        sign = 1
    poly = chain[0]
    for other in chain[1:]:
        poly = multiply(poly,other)
    size = max(abs(a).max() for a in poly.values())
    result = {}
    for ix,a in poly.items():
        val = sign*np.trace(a,axis1=-2,axis2=-1)
        if sum(ix)>6 or ix[4]%2:
            if abs(val).max()>size*1.e-10:
                raise ArithmeticError("Unexpected loop momentum rank")
        else:
            result[ix] = val
    return result


def bosons(k,scale):
    q,r,K,*_ = frame(k,4)
    total = np.zeros((3,len(slots)),complex)
    for _,i,links,sym in out.cycles("A"):
        if i is None:
            A,B = r,-K
        else:
            A,B = -[-K,q,r][i],np.zeros(4)
        N = len(links)
        a,b = [out.mass2[x]/W for x in links[:2]]
        lookup = moments(N,a,b,int(i!=0),ref.z*scale**2/W,A,B)
        def polynomial(D):
            u,v,h,*_ = frame(k,D)
            shifts = [u,-v] if i is None else [[-h,u,v][i]]
            return contraction(k,i,links,[np.zeros(D),*shifts],D)
        five,six = [polynomial(D) for D in (5,6)]
        for ix,value in five.items():
            extra = ix[-1]//2
            J = lookup(ix[:4],extra)*sym*W**(2-N)
            # A single closed vector trace is linear in D. The extra
            # radial variable has dimension D-4, with spacelike metric.
            four = 2*value-six[ix]
            if extra:
                coefficient = (-1)**(extra+1)*2**extra*factorial(extra-1)
                total[1] += coefficient*J[0]*four
            else:
                total += J[:,None]*four
                total[1] -= 2*J[0]*(six[ix]-value)
    return ref.C*total


def fermions(k,scale):
    """Sum massive charged doublet members with their actual weak partners."""
    q,r,K,U,X,Y,_ = frame(k,4)
    total = np.zeros((3,len(slots)),complex)
    for field in ch.species:
        m,Q,t = ch.species64(field)
        if not Q:
            continue
        partner = ch.species64(ch.partners[field])[0]
        p,x,y = (q,X,Y) if t<0 else (r,Y,X)
        # Shift the loop origin to the line between W insertions.
        lookup = moments(3,partner**2/W,m**2/W,1,ref.z*scale**2/W,K-p,-K)
        A = np.zeros((3,5,5,5),complex)
        for ix in product(range(5),repeat=3):
            A[(slice(None),*ix)] = lookup(tuple(ix.count(j) for j in range(1,5)))/W
        A[1] -= A[0]
        def link(v):
            return M*np.stack([ref.matrix(v,ref.adj),*ref.adj])
        u = np.array([ref.matrix(a) for a in U])
        b = np.array([ref.matrix(a,ref.adj) for a in U])
        a = np.array([ref.matrix(a) for a in x])
        d = np.array([ref.matrix(a) for a in y])
        middle = d[:,None]@link(np.zeros(4))@a[:,None]
        left = np.einsum("nijk,iab,sjbc,kcd->nsad",A,link(p-K),middle,link(p),optimize=True)
        right = m*m*np.einsum("nj,sjab->nsab",A[:,0,:,0],middle)
        fac = ch.colors[field]*ref.e*Q*ref.C*ref.g**2/2
        total += fac*(np.einsum("sab,nsba->ns",u,left)+np.einsum("sab,nsba->ns",b,right))
    return total


def project(k,scale):
    result = []
    B = tree(k)
    for i,(proper,ct) in enumerate(zip([bosons(k,scale),fermions(k,scale)],hvv.counterterms(scale))):
        relative = ct["dZ_WW"]
        if i==0:
            relative += ct["de_over_e"]+ct["dZ_AA"]/2+ew.cw/ew.sw*ct["dZ_ZA"]/2
        shift = ch.ct_array(relative)[:,None]*B
        result.append(np.array([proper,shift]))
    return B,np.array([*result,sum(result)])


def discontinuity():
    """Imaginary derivative of the transverse W self energy from the open doublets."""
    total = 0.
    for up,down,_,_ in ch.doublets:
        a,b = [(ch.species64(f)[0]/M)**2 for f in (up,down)]
        if sqrt(a)+sqrt(b)>=1:
            continue
        d = sqrt((1-a-b)**2-4*a*b)
        x,y = (1+a-b-d)/2,(1+a-b+d)/2
        # Derivative of the cut integral, including the moving boundaries.
        value = (y*y-x*x)-2*(y**3-x**3)/3
        value += sum((r*(1-r))**2/d for r in (x,y))
        total += ch.colors[up]*value
    return np.pi*ref.C*ref.g**2*total


def resolve(k,values):
    """Decompose and verify the three form factors without dividing by K²."""
    T = dict(zip(slots,values))
    F = -T["tzz"]/(2*ref.e*M)
    G = T["zxz"]/(ref.e*M*k)
    H = G-F-(T["txx"]-T["tzz"])/(ref.e*M*k*k)
    q,r,K,U,X,Y,metric = frame(k,4)
    def dot(a,b):
        return np.sum(a*b*metric,axis=-1)
    reconstruction = ref.e*M*(
        F*dot(X,Y)*dot(q-r,U)+G*(dot(X,K)*dot(Y,U)-dot(Y,K)*dot(X,U))
        -H*dot(q-r,U)*dot(X,K)*dot(Y,K)/2)
    return np.array([F,G,H]),abs(values-reconstruction).max()


def generate(output):
    data,form = [],[]
    checks = []
    branch = discontinuity()
    for scale in (1,2):
        k = .5
        B,T = project(k,scale)
        _,alternative = project(-.75,scale)
        np.testing.assert_allclose(resolve(k,B)[0],[1.,2.,0.],atol=1.e-14)
        for name,(proper,ct),other in zip(("bosons","fermions","full"),T,alternative):
            uv,finite,ir = proper+ct
            poles = max(abs(uv).max(),abs(ir).max())
            ward = abs(finite[18:]).max()
            moments,projection = resolve(k,finite)
            alternate = resolve(-.75,other.sum(axis=0)[1])[0]
            cross = abs(moments-alternate).max()
            f,g,h = moments
            cut = abs(f-(0 if name=="bosons" else 1j*branch))
            checks.append([poles,ward,projection,cross,cut])
            print(name,scale,"F1,F2,F3",*moments,"checks",*checks[-1])
            form.append([name,scale*sqrt(ref.z),*(x for z in (f,g,h,g-2*f,2*f-g+h)
                                                    for x in (z.real,z.imag))])
            for j,s in enumerate(slots[:18]):
                pairs = (B[j],proper[0,j],proper[1,j],ct[0,j],ct[1,j],uv[j],ir[j],finite[j])
                data.append([s,name,scale*sqrt(ref.z),*(x for z in pairs for x in (z.real,z.imag))])
        if scale==1:
            base = T.sum(axis=1)
        else:
            change = abs(base-T.sum(axis=1)).max()
    errors = np.r_[np.max(checks,axis=0),change]
    print("Max poles, Ward, projection, transfer, cut, scale",*errors)
    if not np.isfinite(errors).all() or max(errors)>1.e-11:
        raise ArithmeticError("Failed static vertex controls")
    for filename,header,terms,rows in (
            ("reference.csv","spin sector mu","born proper_uv proper ct_uv ct uv ir full",data),
            ("moments.csv","sector mu","F1 F2 F3 dipole quadrupole",form)):
        with (output/filename).open("w") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow([*header.split(),*(f+"_"+p for f,p in product(terms.split(),("re","im")))])
            writer.writerows(rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    generate(parser.parse_args().output)
