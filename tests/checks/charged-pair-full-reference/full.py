#!/usr/bin/env python3
"""Signed virtual EW corrections to distinct charged-lepton annihilation channels."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product
from math import acosh, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"exchange-pair-reference"))
import exchange

ch, ref, ww, ew = exchange.ch, exchange.ref, exchange.ww, exchange.ew
lower, mp = exchange.lower, exchange.mp
grid = [(500.,.4),(800.,-.27)]
channels = [("e","m"),("e","l"),("m","l"), *product("eml","udscbt")]


def boxes(tensor,beam,field,energy,cosine,reverse):
    """Join the two charged currents with all allowed boson pairs."""
    me = ch.species64(beam)[0]
    m,Q,t = ch.species64(field)
    E = energy/2
    initial,anti = ref.external(E,me,1.)
    out,antiout = ref.external(E,m,cosine)
    P = np.array([energy,0.,0.,0.])
    p1 = np.array([E,0.,0.,sqrt(E*E-me*me)])
    p = sqrt(E*E-m*m)
    p3 = np.array([E,p*sqrt(1-cosine*cosine),0.,p*cosine])
    s,a,b = energy**2,me*me,m*m
    result = np.zeros((3,2,2,2,2),complex)

    def spins(name):
        return list(enumerate(ww.metric)) if name=="A" else lower.polarizations(name)

    for X,Y in [*product(("A","Z","h"),repeat=2),("W","W")]:
        mi,mf = ((ch.species64(ch.partners[k])[0] for k in (beam,field))
                 if X=="W" else (me,m))
        for near in ([t<0] if X=="W" else [True,False]):
            target,sign = (p3,1) if near else (P-p3,-1)
            delta = p1-target
            x,y = ch.v.mass[X],ch.v.mass[Y]
            start,end,flow = p1,target,-1
            if reverse:
                x,y = y,x
                start,end,flow = p1-P,target-P,1
            ri,rf = flow*start,flow*end
            moments = [
                tensor([-P,rf],[s,b,b],[x,y,mf]),
                tensor([-P,ri],[s,a,a],[x,y,mi]),
                tensor([-P],[s],[x,y]),
                tensor([ri,-P,rf],[a,a,b,b,s,-delta@delta],[x,mi,y,mf])]
            # The internal line on each side is affine after division.
            upper,lower_line = {},{}
            for (i,w),(j,z) in product(spins(X),spins(Y)):
                U,V = ((X,i),(Y,j)) if near else ((Y,j),(X,i))
                if i not in upper:
                    upper[i] = lower.endpoint((X,i),initial,p1,-1,me,mi,me,-1.,-.5)
                if j not in lower_line:
                    lower_line[j] = lower.endpoint((Y,j),anti,P-p1,1,me,me,mi,-1.,-.5)
                row = lower.endpoint(U,out,p3,-1,m,m,mf,Q,t)
                col = lower.endpoint(V,antiout,P-p3,1,m,mf,m,Q,t)
                hi,qi = lower.shifted(lower.divide(lower_line[j],upper[i],mi),start,flow)
                hf,qf = lower.shifted(lower.divide(row,col,mf),sign*end,sign*flow)
                for I,(u,v) in zip(moments,((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                    result += w*z*np.einsum("aji,vab,bkl->vijkl",u,I,v)
    return ww.C*result


def two_fermions(tensor,energy,name,ext,internal,pair,basis):
    """All spatial photon, full Z and Higgs components on one open line."""
    p,q = (basis @ r for _,r in pair)
    m,f = ext[0],internal[0]
    args = ([-p,-q],[m*m,energy**2,m*m],[ww.masses[name],f*f,f*f])
    I = tensor(*args)
    if name=="A":
        ir = tensor(*args,ir=1)[1]-I[1]
        soft = ir[0,0,0]
        ir[0,0,0] = 0.
        np.testing.assert_allclose(ir,0.,atol=1.e-12)

    def links(state):
        k = np.vstack([np.zeros(4),energy*basis])
        line = np.array([[ch.v.raw_ends(point,name,i,ext,internal,state)
                          for point in k] for i in range(4)])
        line[:,1:] = (line[:,1:]-line[:,:1])/energy
        return np.einsum("ij,jabcd->iabcd",basis,line)

    left,right = links(pair[0]),links(pair[1])
    values = []
    for parent in ("A","Z","h"):
        slots = [0] if parent=="h" else range(4)
        terms = [(ref.vertex(parent,i,f,*internal),basis.T[i].reshape(2,2),0)
                 for i in slots]
        raw = ch.v.contracted(left,right,terms)[0].reshape(4,5,4,5,2,2,4)
        result = np.zeros((2,3,4,2,2),complex)
        for axis in (2,3):
            letters = [0,1,2,axis+1]
            block = raw[:,letters][:,:,:,letters]
            for full in (False,True):
                spin = ww.projector(ww.polynomial(axis),name,full)
                if name=="h":
                    spin *= -1
                poly = np.einsum("iajbuvh,cdij->abcdhuv",block,spin)
                result[int(full),:2] += ww.average(I,poly,4,axis,full)
                if name=="A":
                    result[int(full),2] += soft*poly[0,0,0,0]/2
        if name!="h":
            # The direct contraction outside the two spinor links is
            # (2-D) on the vector coupling and D on a scalar coupling.
            result[1,1] -= (.5 if parent=="h" else 1.)*result[0,0]
        values.append(result[1])
    return ww.C*np.stack(values,axis=1)


def two_bosons(tensor,energy,ext,partner,pair,basis):
    p,q = (basis@r for _,r in pair)
    result = np.zeros((3,3,4,2,2),complex)
    m = ext[0]
    for X,Y in (("Z","h"),("h","Z"),("Z","Z"),("h","h"),("W","W")):
        f = partner[0] if X=="W" else m
        loop = ch.b.open_line(X,Y,ext,f,pair,basis)
        I = tensor([-p,-q],[m*m,energy**2,m*m],[f*f,ww.masses[X],ww.masses[Y]])
        for i in ([0,1,2] if X=="W" else [2] if X==Y else [1]):
            source = np.zeros((3,4,4))
            source[i] = np.eye(4)
            value = ch.b.evaluate(X,Y,loop,source.reshape(3,4,2,2),p,q,ext[2],I,True,np.zeros(4))
            result[:2,i] += value.reshape(2,2,2,4).transpose(0,3,1,2)
    return ww.C*result


def currents(tensor,field,leg,energy,angle,scale):
    ext,partner = (ch.species64(n) for n in (field,ch.partners[field]))
    m,Q,_ = ext
    pair = ch.v.line(leg,ext,energy,angle)
    basis = ch.b.axes(angle,False)
    vertex = two_bosons(tensor,energy,ext,partner,pair,basis)
    for name in ("A","Z","h","W"):
        internal = partner if name=="W" else ext
        vertex += two_fermions(tensor,energy,name,ext,internal,pair,basis)
    vertex = np.einsum("ij,...ajkl->...aikl",basis.T,vertex)

    # Real on-shell residues. Both external ends of a scalar have
    # different chiralities. Its mass counterterm changes the Yukawa.
    dm,L,R = ch.external(field,scale)
    a,b = ch.massless_shifts(ch.species[field][0],(ew.e*ch.species[field][1])**2,scale)
    dm,L,R = dm+a,L+b,R+b
    scalar_shift = dm+(L+R)/2
    row,col = (u for u,_ in pair)
    B = np.zeros((3,4,2,2),complex)
    ct = np.zeros_like(vertex)
    for i,parent in enumerate(("A","Z","h")):
        first,last = (scalar_shift,scalar_shift) if parent=="h" else (L,R)
        U,V = (ch.ct_array(delta)[:,None,None] for delta in (first,last))
        for j,_ in ref.polarizations(parent):
            x,y = ref.vertex(parent,j,m,*ext)(*col)
            A,D = row[0].T.conj()@x,row[1].T.conj()@y
            if not j:
                A[0,1] = A[1,0] = D[0,1] = D[1,0] = 0.
            B[i,j] = A+D
            ct[:,i,j] = U*A+V*D
    if not leg:
        B,vertex,ct = (x.swapaxes(-1,-2) for x in (B,vertex,ct))
    return B,vertex,ct


@lru_cache(None)
def insertions(energy,scale):
    """Transverse, mixed, longitudinal and scalar exchange factors."""
    u,ct = ch.common(scale)
    s,z,h = mp.mpf(energy)**2,ew.z,ew.h
    gap = h-z-s
    B = u.bubble(s,z,h).value
    moment = (gap*gap*B+gap*u.A(z)+(2*s-gap)*u.A(h))/(4*s)
    longitudinal = u.prefactor*(z*B-moment+u.A(h)/4)/(ew.sw*ew.cw)**2

    def closed(p):
        aa = zz = az = scalar = parallel = ew.Terms()
        for field,(m,Q,t) in ch.species.items():
            n,a = ch.colors[field],m*m
            K = n*ew.C
            gv = (t/2-Q*ew.sw**2)/(ew.sw*ew.cw)
            ga = t/(2*ew.sw*ew.cw)
            b = u.bubble(p,a,a).value if a else ew.Terms(1,0,2+mp.log(u.mu2/p)+1j*mp.pi)
            logm = u.log(a) if a else ew.Terms()
            vector = 4*K*ew.e**2/3*((p+2*a)*b-2*a*logm-p/3)
            aa += Q**2*vector
            az += gv*Q*vector
            zz += (gv**2+ga**2)*vector-2*K*z*a*b/ew.vev**2
            scalar -= 2*K*a/ew.vev**2*(2*u.A(a)+(4*a-p)*b)
            parallel -= 2*K*z*a*b/ew.vev**2
        return aa,zz,az,parallel,scalar

    def real(term):
        return ew.Terms(term.uv,term.ir,mp.re(term.finite))
    aa,zz,az,parallel,scalar = closed(s)
    dz = ct["dM2_Z"]+real(closed(z)[1])
    dh = ct["dM2_H"]+real(closed(h)[4])
    de,ds,dc,dv = (ct[k] for k in ("de_over_e","ds_over_s","dc_over_c","dv_over_v"))
    proper = [-(u.sigma("AA",s)+aa)/s,-(u.sigma("ZZ",s)+zz)/(s-z),
              -(u.sigma("AZ",s)+az)/s,(longitudinal+parallel)/z,-(u.sigma("HH",s)+scalar)/(s-h)]
    shifts = [2*de,2*(de-ds-dc)+dz/(s-z),-2*ew.sw*ds/ew.cw,-2*dv,-2*dv+dh/(s-h)]
    return np.array([[(complex(x.uv),complex(x.finite),complex(x.ir)) for x in vals]
                     for vals in (proper,shifts)])


def combine(incident,final,boxes,energy,scale):
    s = energy**2
    def tree(A,B):
        def spatial(i,j):
            return -np.einsum("...aij,...akl->...ijkl",A[...,i,1:,:,:],B[...,j,1:,:,:])

        def time(i):
            return -np.einsum("...ij,...kl->...ijkl",A[...,i,0,:,:],B[...,i,0,:,:])
        blocks = [spatial(0,0)/s,spatial(1,1)/(s-ww.z),
                  (spatial(0,1)+spatial(1,0))/(s-ww.z),time(1)/ww.z,time(2)/(s-ww.h)]
        full = blocks[0]+blocks[1]+blocks[3]+blocks[4]
        return full,np.stack(blocks)

    B,blocks = tree(incident[0],final[0])
    proper,ct = np.einsum("avn,vijkl->anijkl",insertions(energy,scale),blocks)
    proper += tree(incident[1],final[0])[0]+tree(incident[0],final[1])[0]+boxes
    ct += tree(incident[2],final[0])[0]+tree(incident[0],final[2])[0]
    return B,proper,ct


def soft(beam,field,energy,cosine):
    def cusp(r,time=False):
        return (acosh(r)-(1j*pi if time else 0.))/sqrt(1-1/r**2)
    a,Q,_ = ch.species64(beam)
    b,q,_ = ch.species64(field)
    E = energy/2
    p = sqrt((E*E-a*a)*(E*E-b*b))*cosine
    initial = cusp(energy**2/(2*a*a)-1,True)-1
    final = cusp(energy**2/(2*b*b)-1,True)-1
    cross = cusp((E*E-p)/(a*b))-cusp((E*E+p)/(a*b))
    return 2*ww.e**2*ww.C*(Q**2*initial+q**2*final+2*Q*q*cross)


def generate(folder,destination):
    rows,raw,checks,previous = [],[],[],{}
    for scale in (1,2):
        _,tensor = exchange.integrals(folder/"ew-weak-lower-reference.so",scale)
        cases = []
        for beam,field in channels:
            for E,x in grid:
                box = boxes(tensor,beam,field,E,x,False)
                repeat = boxes(tensor,beam,field,E,x,True)
                cases.append((beam,field,E,x,box,abs(box-repeat).max()))
        library = folder/"ew-ww-current-reference.so"
        tensor = ww.tensors(library)
        if scale!=1:
            lib = ct.CDLL(str(library.resolve()))
            lib.start.argtypes = [ct.c_double]
            lib.start.restype = ct.c_int
            if lib.start(ww.z*scale**2)!=113:
                raise ArithmeticError("Expected binary128 COLLIER")
        current = lru_cache(None)(currents)
        for beam,field,E,x,box,routing in cases:
            incoming = current(tensor,beam,0,E,1.,scale)
            outgoing = current(tensor,field,1,E,x,scale)
            B,proper,local = combine(incoming,outgoing,box,E,scale)
            uv,finite,ir = proper+local
            norm = np.linalg.norm(B)
            if not norm or not np.isfinite([B,uv,finite,ir]).all():
                raise ArithmeticError("Invalid amplitude")
            key = beam,field,E
            delta = 0. if scale==1 else abs(finite-previous[key]-log(4)*ir).max()
            previous[key] = finite
            errors = np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-soft(beam,field,E,x)*B).max(),
                               delta,abs(local.imag).max(),routing])/norm
            checks.append(errors)
            print(beam,field,E,scale,B[0,1,0,1],finite[0,1,0,1],*errors,flush=True)
            for idx in np.ndindex(B.shape):
                base = [beam,field,E,x,scale*sqrt(ww.z),*(2*j-1 for j in idx),B[idx].real]
                rows.append([*base,ir[idx].real,ir[idx].imag,finite[idx].real,finite[idx].imag])
                p,v,s = proper[(slice(None),*idx)]
                q,c,y = local[(slice(None),*idx)]
                raw.append([*base,p.real,s.real,s.imag,v.real,v.imag,q.real,y.real,c.real,uv[idx].real])
    worst = np.max(checks,axis=0)
    print(len(rows),"signed spins. Max phase, UV, soft, scale, CT phase and routing / tree norm",*worst)
    if len(rows)!=64*len(channels) or not np.isfinite(worst).all() or max(worst)>1.e-10:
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
