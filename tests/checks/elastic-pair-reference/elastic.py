#!/usr/bin/env python3
"""Independent Feynman check of elastic charged-lepton annihilation."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"charged-pair-full-reference"))
import full

ch,ref,ww,ew = full.ch,full.ref,full.ww,full.ew
mp,lower = full.mp,full.lower


class Event:
    def __init__(self,field,E,z):
        self.field,self.energy,self.cosine = field,E,z
        self.ext = ch.species64(field)
        self.partner = ch.species64(ch.partners[field])
        m = self.m = self.ext[0]
        k = self.k = sqrt(E**2/4-m*m)
        self.s = E**2
        self.t = -2*k*k*(1-z)
        self.u = -2*k*k*(1+z)
        a,b = ref.external(E/2,m,1.)
        c,d = ref.external(E/2,m,z)
        self.states = (a,b,c,d)
        self.p1 = np.array([E/2,0.,0.,k])
        self.p3 = np.array([E/2,k*sqrt(1-z*z),0.,k*z])
        self.p2,self.p4 = self.p1*ww.metric,self.p3*ww.metric
        self.P = self.p1-self.p3


def boxes(tensor,r,reverse):
    """Cross legs two and three before reducing both open spinor polynomials."""
    m,Q,T = r.ext
    d = m*m
    initial,anti,out,antiout = r.states
    result = np.zeros((3,2,2,2,2),complex)
    def spins(name):
        return list(enumerate(ww.metric)) if name=="A" else lower.polarizations(name)

    for X,Y in [*product(("A","Z","h"),repeat=2),("W","W")]:
        f = r.partner[0] if X=="W" else m
        for near in ([True] if X=="W" else [True,False]):
            target,sign = (-r.p2,1) if near else (r.p4,-1)
            x,y = ch.v.mass[X],ch.v.mass[Y]
            start,end,flow = r.p1,target,-1
            if reverse:
                x,y = y,x
                start,end,flow = r.p1-r.P,target-r.P,1
            ri,rf = flow*start,flow*end
            moments = [
                tensor([-r.P,rf],[r.t,d,d],[x,y,f]),
                tensor([-r.P,ri],[r.t,d,d],[x,y,f]),
                tensor([-r.P],[r.t],[x,y]),
                tensor([ri,-r.P,rf],[d,d,d,d,r.t,r.s if near else r.u],[x,f,y,f])]
            for (i,w),(j,z) in product(spins(X),spins(Y)):
                U,V = ((X,i),(Y,j)) if near else ((Y,j),(X,i))
                tail = lower.endpoint((X,i),initial,r.p1,-1,m,f,m,Q,T)
                head = lower.endpoint((Y,j),out,r.p3,-1,m,m,f,Q,T)
                row = lower.endpoint(U,anti,r.p2,1,m,m,f,Q,T)
                col = lower.endpoint(V,antiout,r.p4,1,m,f,m,Q,T)
                # Reverse just the crossed longitudinal polarizations.
                if j=="q":
                    head *= -1
                if U[1]=="q":
                    row *= -1
                hi,qi = lower.shifted(lower.divide(head,tail,f),start,flow)
                hf,qf = lower.shifted(lower.divide(row,col,f),sign*end,sign*flow)
                for I,(A,B) in zip(moments,((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                    result += w*z*np.einsum("aki,vab,bjl->vijkl",A,I,B)
    return ww.C*result


def breit(r,anti):
    """Boost by opposite rapidities on the two lines, retaining their original spins."""
    c,d = sqrt((1+r.cosine)/2),sqrt((1-r.cosine)/2)
    direction = np.array([d,0.,c])
    rest = sqrt(r.m*r.m-r.t/4)
    C,S = r.energy/(2*rest),r.k*c/rest*(-1 if anti else 1)
    boost = np.eye(4)
    boost[0,0] = C
    boost[0,1:] = boost[1:,0] = -S*direction
    boost[1:,1:] += (C-1)*np.outer(direction,direction)
    H = sqrt((C+1)/2)
    K = S/(2*H)*np.einsum("i,ijk->jk",direction,ref.sigma[1:])

    def transformed(state,p):
        spin = (H*np.eye(2)+K)@state[0],(H*np.eye(2)-K)@state[1]
        return spin,boost@p

    a,b,c,d = r.states
    pairs = [(b,-r.p2),(d,-r.p4)] if anti else [(c,r.p3),(a,r.p1)]
    return pairs,[transformed(*args) for args in pairs],boost


def current(tensor,r,scale,anti,rotate):
    """A, Z and scalar currents at spacelike transfer. The W partner is massless."""
    original,pair,boost = breit(r,anti)
    basis = ch.b.axes(-sqrt((1-r.cosine)/2),rotate)
    m = r.m
    size = sqrt(-r.t)
    def spacelike(shifts,inv,masses,**kwargs):
        # The scale of the polynomial probes is positive. The actual
        # invariant passed to the triangle is signed.
        if len(inv)!=3 or not np.isclose(inv[1],-r.t):
            raise ValueError("Unexpected triangle")
        return tensor(shifts,[inv[0],r.t,inv[2]],masses,**kwargs)

    vertex = full.two_bosons(spacelike,size,r.ext,r.partner,pair,basis)
    for name in ("A","Z","h","W"):
        internal = r.partner if name=="W" else r.ext
        vertex += full.two_fermions(spacelike,size,name,r.ext,internal,pair,basis)
    vertex = np.einsum("ij,...ajkl->...aikl",basis.T,vertex)
    vertex[:,:2] = np.einsum("ij,...ajkl->...aikl",boost.T,vertex[:,:2])

    dm,L,R = ch.external(r.field,scale)
    a,b = ch.massless_shifts(ch.species[r.field][0],ew.e**2,scale)
    dm,L,R = dm+a,L+b,R+b
    scalar = dm+(L+R)/2
    row,col = (state for state,_ in original)
    B = np.zeros((3,4,2,2),complex)
    ct = np.zeros_like(vertex)
    for i,parent in enumerate(("A","Z","h")):
        first,last = (scalar,scalar) if parent=="h" else (L,R)
        U,V = (ch.ct_array(delta)[:,None,None] for delta in (first,last))
        raw = np.zeros((4,2,2),complex)
        for j,_ in ref.polarizations(parent):
            action = ref.vertex(parent,j,m,*r.ext)
            x,y = action(*col)
            A,D = row[0].T.conj()@x,row[1].T.conj()@y
            B[i,j] = A+D
            ct[:,i,j] = U*A+V*D
            raw[j] = ref.paired(pair[0][0],action(*pair[1][0]))
        expected = raw if i==2 else np.einsum("ij,jab->iab",boost.T,raw)
        np.testing.assert_allclose(B[i],expected,rtol=1.e-12,atol=1.e-12)
    if not anti:
        B,vertex,ct = (x.swapaxes(-1,-2) for x in (B,vertex,ct))
    return B,vertex,ct


@lru_cache(None)
def closed(p,scale):
    """Real closed-doublet pole shifts and spacelike self-energy factors."""
    u,_ = ch.common(scale)
    AA = ZZ = AZ = ZL = HH = ew.Terms()
    for name,(mass,Q,t3) in ch.species.items():
        a = mass**2
        K = ch.colors[name]*ew.C
        v = (t3/2-Q*ew.sw**2)/(ew.sw*ew.cw)
        b = t3/(2*ew.sw*ew.cw)
        if a:
            scalar = u.bubble(p,a,a).value
            B = ew.Terms(1,0,mp.re(scalar.finite))
            A = u.A(a)
        else:
            B = ew.Terms(1,0,2+mp.log(u.mu2/abs(p)))
            A = ew.Terms()
        vector = 4*K*ew.e**2*((p+2*a)*B-2*A+2*a-p/3)/3
        longitudinal = -2*K*a*ew.z*B/ew.vev**2
        AA += Q**2*vector
        AZ += Q*v*vector
        ZZ += (v*v+b*b)*vector+longitudinal
        ZL += longitudinal
        HH -= 2*K*a/ew.vev**2*(2*A+(4*a-p)*B)
    return AA,ZZ,AZ,ZL,HH


@lru_cache(None)
def insertions(transfer,scale):
    u,ct = ch.common(scale)
    t,z,h = mp.mpf(transfer),ew.z,ew.h
    if t>=0:
        raise ValueError("Expected spacelike momentum transfer")
    A,Z,X,L,H = closed(t,scale)
    gap = h-z-t
    B = u.bubble(t,z,h).value
    longitudinal = (gap**2*B+gap*u.A(z)+(2*t-gap)*u.A(h))/(4*t)
    L += u.prefactor*(z*B-longitudinal+u.A(h)/4)/(ew.sw*ew.cw)**2
    proper = [-(A+u.sigma("AA",t))/t,-(Z+u.sigma("ZZ",t))/(t-z),
              -(X+u.sigma("AZ",t))/t,L/z,-(H+u.sigma("HH",t))/(t-h)]
    dZ = closed(z,scale)[1]+ct["dM2_Z"]
    dH = closed(h,scale)[4]+ct["dM2_H"]
    e,s,c,v = (ct[k] for k in ("de_over_e","ds_over_s","dc_over_c","dv_over_v"))
    local = [2*e,2*(e-s-c)+dZ/(t-z),-2*ew.sw*s/ew.cw,-2*v,-2*v+dH/(t-h)]
    return np.array([[(complex(x.uv),complex(x.finite),complex(x.ir)) for x in group]
                     for group in (proper,local)])


def combine(r,left,right,box,scale):
    def tree(A,B):
        def longitudinal(i,j):
            return np.einsum("a,...aik,b,...bjl->...ijkl",r.P,A[...,i,:,:,:],r.P,B[...,j,:,:,:])/r.t

        def transverse(i,j):
            return (np.einsum("a,...aik,...ajl->...ijkl",ww.metric,A[...,i,:,:,:],B[...,j,:,:,:])
                    -longitudinal(i,j))
        H = np.einsum("...ik,...jl->...ijkl",A[...,2,0,:,:],B[...,2,0,:,:])
        terms = (transverse(0,0)/r.t,transverse(1,1)/(r.t-ww.z),
                 (transverse(0,1)+transverse(1,0))/(r.t-ww.z),
                 -longitudinal(1,1)/ww.z,-H/(r.t-ww.h))
        return terms[0]+terms[1]+terms[3]+terms[4],np.stack(terms)
    born,terms = tree(left[0],right[0])
    proper,local = np.einsum("avn,vijkl->anijkl",insertions(r.t,scale),terms)
    proper += box+tree(left[1],right[0])[0]+tree(left[0],right[1])[0]
    local += tree(left[2],right[0])[0]+tree(left[0],right[2])[0]
    return born,proper,local


def generate(folder,destination):
    rows,raw,checks,previous = [],[],[],{}
    for scale in (1,2):
        _,tensor = full.exchange.integrals(folder/"ew-weak-lower-reference.so",scale)
        cases = []
        for f,(E,x) in product("eml",full.grid):
            r = Event(f,E,x)
            s = full.boxes(tensor,f,f,E,x,False)
            t = boxes(tensor,r,False)
            ds = abs(s-full.boxes(tensor,f,f,E,x,True)).max()
            dt = abs(t-boxes(tensor,r,True)).max()
            cases.append((r,s,t,max(ds,dt)))
        library = folder/"ew-ww-current-reference.so"
        tensor = ww.tensors(library)
        if scale!=1:
            lib = ct.CDLL(str(library.resolve()))
            lib.start.argtypes = [ct.c_double]
            lib.start.restype = ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ArithmeticError("Expected binary128 COLLIER")
        for r,bs,bt,routing in cases:
            f,E,x = r.field,r.energy,r.cosine
            initial = full.currents(tensor,f,0,E,1.,scale)
            final = full.currents(tensor,f,1,E,x,scale)
            direct = full.combine(initial,final,bs,E,scale)
            def crossed(rotate):
                left = current(tensor,r,scale,False,rotate)
                right = current(tensor,r,scale,True,rotate)
                return combine(r,left,right,bt,scale)
            exchange,check = crossed(False),crossed(True)
            rotation = max(abs(a-b).max() for a,b in zip(exchange,check))
            B,proper,local = (a-b for a,b in zip(direct,exchange))
            uv,finite,ir = proper+local
            norm = np.linalg.norm(B)
            if not norm or not np.isfinite([B,uv,finite,ir]).all():
                raise ArithmeticError("Invalid amplitude")
            key = f,E
            delta = 0. if scale==1 else abs(finite-previous[key]-log(4)*ir).max()
            previous[key] = finite
            errors = np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-full.soft(f,f,E,x)*B).max(),
                               delta,abs(local.imag).max(),routing,rotation])/norm
            checks.append(errors)
            print(f,E,scale,"avg",norm**2/4,np.sum(B*ir)/2,np.sum(B*finite)/2,
                  "spin",B[0,1,0,1],finite[0,1,0,1],*errors,flush=True)
            for idx in np.ndindex(B.shape):
                base = [f,f,E,x,scale*sqrt(ww.z),*(2*j-1 for j in idx),B[idx].real]
                rows.append([*base,ir[idx].real,ir[idx].imag,finite[idx].real,finite[idx].imag])
                p,v,s = proper[(slice(None),*idx)]
                q,c,y = local[(slice(None),*idx)]
                raw.append([*base,p.real,s.real,s.imag,v.real,v.imag,q.real,y.real,c.real,uv[idx].real])
    worst = np.max(checks,axis=0)
    print(len(rows),"signed spins. Max phase, UV, soft, scale, CT phase, route and rotation / tree norm",*worst)
    if len(rows)!=192 or not np.isfinite(worst).all() or max(worst)>1.e-10:
        raise ArithmeticError("Failed virtual controls")
    labels = "beam field energy cosine mu h1 h2 h3 h4 born "
    for name,header,data in (("reference","ir_re ir_im re im",rows),
                             ("bare","bare_uv bare_ir_re bare_ir_im bare_re bare_im ct_uv ct_ir ct_re uv",raw)):
        with (destination/(name+".csv")).open("w") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow((labels+header).split())
            writer.writerows(data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
