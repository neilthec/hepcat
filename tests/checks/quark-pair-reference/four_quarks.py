#!/usr/bin/env python3
"""Independent two-spinor Feynman amplitudes, resolved in a singlet and an octet."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product,combinations
from math import acosh,log,pi,sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'charged-pair-full-reference'))
import full

ch,ew,ref,ww = full.ch,full.ew,full.ref,full.ww
lower,mp = full.lower,full.mp
g = float(ch.inputs["GG"])
CA,CF,TR = 3.,4./3.,.5
generations = ('ud','cs','tb')
families = [(i,j) for I,J in combinations(generations,2) for i,j in product(I,J)]
beta = (11*CA-4*TR*6)/3
names = ('ew','mixed','qcd')
singlet,octet = (1.,0.),(0.,1.)
direct,crossed = (2/9,7/6),(2/9,-1/3)


def verify_colors():
    """Explicit fundamental generators, without a projection fitted to amplitudes."""
    matrices = []
    for i,j in combinations(range(3),2):
        for c in (1.,1.j):
            a = np.zeros((3,3),complex)
            a[i,j],a[j,i] = c/2,c.conjugate()/2
            matrices.append(a)
    matrices += [np.diag([1.,-1.,0.])/2,np.diag([1.,1.,-2.])/(2*sqrt(3))]
    S = np.einsum("ji,kl->ijkl",np.eye(3),np.eye(3))
    def color(M,N):
        return np.einsum("ji,kl->ijkl",M,N)
    O = sum(color(a,a) for a in matrices)
    D = sum(color(b@a,a@b) for a,b in product(matrices,repeat=2))
    X = sum(color(b@a,b@a) for a,b in product(matrices,repeat=2))
    def check(x,y):
        np.testing.assert_allclose(x,y,atol=2.e-15,rtol=2.e-15)
    check(np.array([[np.vdot(a,b) for a in (S,O)] for b in (S,O)]),np.diag([9.,2.]))
    check(D,direct[0]*S+direct[1]*O)
    check(X,crossed[0]*S+crossed[1]*O)
    check(S.swapaxes(1,2),S/3+2*O)
    check(O.swapaxes(1,2),4*S/9-O/3)
    for b in matrices:
        check(sum(a@b@a for a in matrices),(CF-CA/2)*b)


def boxes(tensor,beam,field,E,z,reverse):
    """Neutral pair exchange. Near connects the incoming and outgoing particles."""
    mi,Q,T = ch.species64(beam)
    mf,R,U = ch.species64(field)
    P = np.array([E,0.,0.,0.])
    k,p = sqrt(E**2/4-mi*mi),sqrt(E**2/4-mf*mf)
    p1,p3 = np.array([E/2,0.,0.,k]),np.array([E/2,p*sqrt(1-z*z),0.,p*z])
    initial,anti = ref.external(E/2,mi,1.)
    out,antiout = ref.external(E/2,mf,z)
    s,a,b = E**2,mi*mi,mf*mf

    def spins(name):
        return list(enumerate(ww.metric)) if name=="A" else lower.polarizations(name)

    result = np.zeros((3,2,3,2,2,2,2),complex)
    for X,Y in [*product(("A","Z","h"),repeat=2),("W","W")]:
        m,n = (ch.species64(ch.partners[which])[0] for which in (beam,field)) if X=="W" else (mi,mf)
        for near in ([T==U] if X=="W" else [True,False]):
            target,sign = (p3,1) if near else (P-p3,-1)
            x,y = ch.v.mass[X],ch.v.mass[Y]
            start,end,flow = p1,target,-1
            if reverse:
                x,y = y,x
                start,end,flow = p1-P,target-P,1
            ri,rf = flow*start,flow*end
            delta = p1-target
            moments = [
                tensor([-P,rf],[s,b,b],[x,y,n]),
                tensor([-P,ri],[s,a,a],[x,y,m]),
                tensor([-P],[s],[x,y]),
                tensor([ri,-P,rf],[a,a,b,b,s,ww.dot(delta,delta)],[x,m,y,n])]
            piece = np.zeros_like(result[0,0])
            for (i,w),(j,v) in product(spins(X),spins(Y)):
                end1,end2 = ((X,i),(Y,j)) if near else ((Y,j),(X,i))
                tail = lower.endpoint((X,i),initial,p1,-1,mi,m,mi,Q,T)
                head = lower.endpoint((Y,j),anti,P-p1,1,mi,mi,m,Q,T)
                row = lower.endpoint(end1,out,p3,-1,mf,mf,n,R,U)
                col = lower.endpoint(end2,antiout,P-p3,1,mf,n,mf,R,U)
                hi,qi = lower.shifted(lower.divide(head,tail,m),start,flow)
                hf,qf = lower.shifted(lower.divide(row,col,n),sign*end,sign*flow)
                for I,(L,H) in zip(moments,((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                    piece += w*v*np.einsum("aji,vab,bkl->vijkl",L,I,H)
            result[0,0] += piece
            convert = g*g/(ww.e**2*Q*R)
            result[1,1] += ((X,Y).count("A")*convert)*piece
            if X==Y=="A":
                for c,w in enumerate(direct if near else crossed):
                    result[2,c] += w*convert**2*piece
    return ww.C*result


def adjoint(tensor,ext,pair,basis,s,born):
    """Proper three-gluon vertex. Both internal polarizations are metric sums."""
    m,Q,_ = ext
    p,q = [basis@k for _,k in pair]
    I = tensor([-p,-q],[m*m,s,m*m],[m*m,0.,0.])
    L = ch.b.open_line("A","A",ext,m,pair,basis)/(ww.e*Q)**2
    value = np.zeros((3,4,2,2),complex)
    for axis in (2,3):
        k = ww.polynomial(axis)
        x,y = -k,k.copy()
        x[0],y[0] = p,-q
        z = -x-y
        T = (np.einsum("ij,ak->aijk",ww.G,(x-y)*ww.metric)
             +np.einsum("jk,ai->aijk",ww.G,(y-z)*ww.metric)
             +np.einsum("ki,aj->aijk",ww.G,(z-x)*ww.metric))
        raw = np.einsum("aijuv,im,jn,fmnh->afhuv",L[[0,1,2,axis+1]],ww.G,ww.G,T)
        value[:2] += np.einsum("zaf,afhuv->zhuv",I[(slice(None),*ww.radial(2)[0])]*ww.radial(2)[1]/2,raw)
    value = np.einsum("ij,vjab->viab",basis.T,value)
    np.testing.assert_allclose(value[0],3*born,rtol=1.e-11,atol=1.e-11)
    # The angular numerator is (4D-4)/D. Its four-dimensional numerator
    # alone would have yielded 12/D. Their difference times the UV pole is -2.
    value[1] -= 2*born
    return ww.C*g**3*CA/2*value


def current(tensor,field,leg,E,z,scale):
    ext = ch.species64(field)
    partner = ch.species64(ch.partners[field])
    pair = ch.v.line(leg,ext,E,z)
    basis = ch.b.axes(z,False)
    m,Q,_ = ext
    A,V,D = full.currents(tensor,field,leg,E,z,scale)
    B = A[0]*g/(ww.e*Q)
    # The neutral proper graphs in A,V,D already include the photon.
    # For mixed order change either the incident boson or the internal one.
    G = np.zeros((3,4,2,2),complex)
    for name in ("A","Z","W","h"):
        internal = partner if name=="W" else ext
        h = full.two_fermions(tensor,E,name,ext,internal,pair,basis)
        h = np.einsum("ij,...ajkl->...aikl",basis.T,h)
        if not leg:
            h = h.swapaxes(-1,-2)
        if name=="A":
            photon = h
        G += h[:,0]*g/(ww.e*internal[1])
    G += D[:,0]*g/(ww.e*Q)
    mass,field_shift = ch.massless_shifts(ch.species[field][0],CF*ch.inputs["GG"]**2,scale)
    shift = ch.ct_array(field_shift)
    induced = CF*(g/(ww.e*Q))**2*photon+shift[:,None,None,None,None]*A
    induced[:,2] += ch.ct_array(mass)[:,None,None,None]*A[2]
    loop = (CF-CA/2)*(g/(ww.e*Q))**3*photon[:,0]+shift[:,None,None,None]*B
    H = adjoint(tensor,ext,pair,basis,E**2,B/g if leg else B.swapaxes(-1,-2)/g)
    loop += H if leg else H.swapaxes(-1,-2)
    return (A,V,D),B,G,induced,loop


@lru_cache(None)
def propagator(invariant,scale):
    model,_ = ch.common(scale)
    s = mp.mpf(invariant)
    # Conventional metric gluon and ghost, MSbar with six massive active quarks.
    branch = mp.log(model.mu2/abs(s))+(1j*mp.pi if s>0 else 0)
    total = CA*ew.Terms(mp.mpf(5)/3,0,mp.mpf(31)/9+mp.mpf(5)/3*branch)
    for field in 'udcsbt':
        m = ch.species[field][0]**2
        B = model.bubble(s,m,m).value
        total -= (4*TR/3)*((s+2*m)*B-2*m*model.log(m)-s/3)/s
    return ww.C*g*g*np.array([complex(total.uv)-beta,complex(total.finite),0.])


def amplitude(beam,final,box,E,scale):
    A,X,Xew,Aq,Xq = beam
    B,Y,Yew,Bq,Yq = final
    def vector(x,y):
        return -np.einsum("...aij,...akl->...ijkl",x[...,1:,:,:],y[...,1:,:,:])
    def scalar(x,y):
        return -np.einsum("...ij,...kl->...ijkl",x[...,0,:,:],y[...,0,:,:])
    s = E**2
    def electroweak(x,y):
        return (vector(x[...,0,:,:,:],y[...,0,:,:,:])/s+
                vector(x[...,1,:,:,:],y[...,1,:,:,:])/(s-ww.z)+
                scalar(x[...,1,:,:,:],y[...,1,:,:,:])/ww.z+
                scalar(x[...,2,:,:,:],y[...,2,:,:,:])/(s-ww.h))
    born,proper,local = full.combine(A,B,box[0,0],E,scale)
    gluon = vector(X,Y)/s
    V = np.copy(box)
    V[0,0] = proper+local
    V[1,0] += electroweak(Aq,B[0])+electroweak(A[0],Bq)
    V[1,1] += (vector(Xew,Y)+vector(X,Yew))/s
    V[2,1] += (vector(Xq,Y)+vector(X,Yq))/s+propagator(s,scale)[:,None,None,None,None]*gluon
    return np.array([born,gluon]),V


def soft(beam,field,E,z,B):
    m,n = ch.species64(beam)[0],ch.species64(field)[0]
    def cusp(r,same):
        return (acosh(r)-(1j*pi if same else 0))/sqrt(1-1/r**2)
    ell = full.soft(beam,field,E,z)
    initial = cusp(E*E/(2*m*m)-1,True)
    final = cusp(E*E/(2*n*n)-1,True)
    k = sqrt((E**2/4-m*m)*(E**2/4-n*n))*z
    t = cusp((E*E/4-k)/(m*n),False)
    u = cusp((E*E/4+k)/(m*n),False)
    s12 = np.diag([-CF,CA/2-CF])
    s13 = -np.stack([octet,direct],axis=1)
    s14 = np.stack([octet,crossed],axis=1)
    colors = (-4*CF*np.eye(2)-2*((initial+final)*s12+2*t*s13+2*u*s14))*ww.C*g*g
    expected = np.zeros((3,*B.shape),complex)
    for color in (0,1):
        expected[color,color] += ell*B[color]
        for dst in (0,1):
            expected[color+1,dst] += colors[dst,color]*B[color]
    return expected


def interference(B,V):
    def norm(a,b):
        return np.sum(a.conj()*b)/2
    results = np.array([.0j]*4)
    for k,v in enumerate(V):
        results[k] += norm(B[0],v[0])
        results[k+1] += 2*norm(B[1],v[1])/9
    return results


def generate(folder,destination):
    rows,checks,previous = [],[],{}
    for scale in (1,2):
        _,tensor = full.exchange.integrals(folder/"ew-weak-lower-reference.so",scale)
        cases = []
        for (beam,field),(E,x) in product(families,full.grid):
            box = boxes(tensor,beam,field,E,x,False)
            repeat = boxes(tensor,beam,field,E,x,True)
            cases.append((beam,field,E,x,box,abs(box-repeat).max()))
        library = folder/"ew-ww-current-reference.so"
        tensor = ww.tensors(library)
        if scale!=1:
            lib = ct.CDLL(str(library.resolve()))
            lib.start.argtypes = [ct.c_double]
            lib.start.restype = ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ArithmeticError("Expected binary128 COLLIER")
        link = lru_cache(None)(current)
        for i,j,E,x,box,routing in cases:
            A = link(tensor,i,0,E,1.,scale)
            Y = link(tensor,j,1,E,x,scale)
            B,V = amplitude(A,Y,box,E,scale)
            uv,finite,ir = V.transpose(2,0,1,3,4,5,6)
            norm = np.linalg.norm(B)
            if not norm or not np.isfinite(B).all() or not np.isfinite(V).all():
                raise ArithmeticError("Invalid amplitude")
            expected = soft(i,j,E,x,B)
            slope = ir.copy()
            slope[2,1] += ww.C*g*g*beta*B[1]
            key = i,j,E
            delta = np.zeros((3,2)) if scale==1 else np.max(abs(finite-previous[key]-log(4)*slope),axis=(2,3,4,5))
            previous[key] = finite
            errors = np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-expected).max(),
                               delta.max(),routing])/norm
            checks.append(errors)
            print(i,j,E,scale,"B",*B[:,0,1,0,1],"Vavg",*interference(B,finite),
                  "errors",*errors,flush=True)
            if max(errors)>1.e-10:
                print("uv",abs(uv).max(axis=(2,3,4,5)),"ir",abs(ir-expected).max(axis=(2,3,4,5)),
                      "slope",delta,flush=True)
            for idx in np.ndindex(B.shape[1:]):
                base = [i,j,E,x,scale*sqrt(ww.z),*(2*k-1 for k in idx)]
                for k,c in product(range(3),range(2)):
                    tree = B[(c,*idx)]
                    p,v = ir[(k,c,*idx)],finite[(k,c,*idx)]
                    rows.append([*base,names[k],(1,8)[c],tree.real,p.real,p.imag,v.real,v.imag])
    worst = np.max(checks,axis=0)
    print(len(rows),"signed coefficients. Max phase, UV, soft, scale, rerouting / tree norm",*worst)
    if len(rows)!=4608 or not np.isfinite(worst).all() or max(worst)>1.e-10:
        raise ArithmeticError("Failed virtual controls")
    labels = "beam field energy cosine mu h1 h2 h3 h4 sector color born ir_re ir_im re im"
    with (destination/"reference.csv").open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(labels.split())
        writer.writerows(rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    verify_colors()
    generate(args.folder,args.output)
