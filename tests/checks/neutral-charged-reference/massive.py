#!/usr/bin/env python3
"""On-shell neutral-boson scattering into massive pairs, Feynman reference only."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product,permutations
from math import acosh,pi,log,sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"neutrino-boson-reference"))
import born as weak

nu,nb,b,ch,ew = weak.nu,weak.nb,weak.b,weak.ch,weak.ew
e,sw,cw,v,gn,gw = nb.e,nb.sw,nb.cw,nb.v,nu.gn,nu.gw
mw,mz,mh,z,h,C = nb.mw,nb.mz,nb.mh,weak.z,weak.h,nu.factor
CFgs2 = float(ch.inputs["GG"]**2)*4/3
names = ("AA","AZ","Ah","ZZ","Zh","hh")
flavors = "emludcsbt"


def channel(name):
    return "nu" if name.startswith("n") else name


def spinor(a,bar=False):
    return nu.sigma(a,bar)


def empty(*shape):
    """Separate external left/right indices and two spinor indices."""
    return np.zeros((*shape,2,2,2,2),complex)


def compose(A,B):
    return np.einsum("...acik,...cbkj->...abij",A,B)


def inverse(p,m):
    S = empty()
    for i in (0,1):
        S[i,i] = spinor(p,not i)
        S[i,1-i] = m*b.identity
    return S/(b.dot(p,p)-m*m)


def vertex(h0,f,pol):
    V = empty(len(pol))
    q = nb.charges(h0,channel(f))
    for j in (0,1):
        if h0=="h":
            V[:,1-j,j] = q[j]*b.identity
        else:
            V[:,j,j] = q[j]*spinor(pol,j)
    return V


def ends(part,f):
    m,Q,t = ch.species64(f)
    L,R = empty(6),empty(6)
    if part=="charged":
        M = ch.species64(ch.partners[f])[0]
        R[:4,0,0] = L[:4,0,0] = gw*b.sigma
        # Absorb the sign of 2t in the charged scalar at both ends.
        R[4,0,1] = L[4,1,0] = sqrt(2)*m/v*b.identity
        R[4,1,0] = L[4,0,1] = -sqrt(2)*M/v*b.identity
    elif part=="neutral":
        R[:4] = L[:4] = vertex("Z",f,np.eye(4))
        for j in (0,1):
            R[4,1-j,j] = L[4,1-j,j] = 2j*t*(-1)**j*m/v*b.identity
            R[5,1-j,j] = L[5,1-j,j] = m/v*b.identity
    elif part=="massless":
        R[:4] = L[:4] = vertex("A",f,np.eye(4))
    else:
        raise ValueError(part)
    return L,R*np.array([1.,-1.,-1.,-1.,-1.,-1.])[:,None,None,None,None]


class Event(nu.Event):
    def __init__(self,name,E,x,f):
        super().__init__(name,E,x)
        self.field = f
        self.m,self.Q,self.t = ch.species64(f)
        k = sqrt(E**2/4-self.m**2)
        self.p[1:] *= 2*k/E
        self.r[1:] *= 2*k/E
        self.bra,self.ket = map(np.array,ch.ref.external(E/2,self.m,x))

    def contract(self,A):
        return np.einsum("aim,...abij,bjn->...mn",self.bra.conj(),A,self.ket)


class Integrals(nu.Integrals):
    def __init__(self,folder):
        super().__init__(folder)
        select = ct.CDLL(str((folder/"box.so").resolve())).select_ir
        select.argtypes = [ct.c_double]
        select.restype = None
        self.select = select

    @lru_cache(1024)
    def shifted(self,offsets,ext,masses,rotate):
        offset,table = self.opened(offsets,ext,masses,rotate)
        I = np.zeros((3,5,5,5),complex)
        I[:2] = table
        # Only the photon/gluon linking the external particles has
        # an infrared singularity. The masses of charged fields are positive.
        if masses[-1]==0:
            self.select(1.)
            try:
                _,other = nu.Integrals.opened.__wrapped__(self,offsets,ext,masses,rotate)
            finally:
                self.select(0.)
            I[2] = other[1]-table[1]
        return offset,I


def fermion_chain(legs,ff,inner,U,offset):
    """Matrix polynomial on the internal matter line with all massive flips."""
    internal = channel(inner)
    m = nb.masses[internal]
    F = empty(1,5)
    for i,j in product((0,1),repeat=2):
        F[0,:,i,j] = nu.right_edge(offset,m,j,i)
    for k,i in enumerate(ff,1):
        leg = legs[i]
        V = vertex(leg.field,inner,leg.pol)
        edge = empty(5)
        for a,d in product((0,1),repeat=2):
            edge[:,a,d] = nu.right_edge(offset+U[k],m,d,a)
        X = compose(edge[None],V[:,None])
        F = compose(X[None,:,None],F[:,None,:,None]).reshape(len(F)*len(V),-1,2,2,2,2)
    return F


def boson_paths(legs,bb,part,f):
    count = len(bb)
    if part=="charged":
        yield [mw]*(1+count),[np.arange(5)]*(1+count)
    elif part=="massless":
        if not bb:
            yield [0.],[np.arange(4)]
    else:
        if any(legs[i].field=="A" for block in bb for i in block):
            return
        for masses in product((mz,mh),repeat=count+1):
            for i,block in enumerate(bb):
                vector = any(legs[j].field=="Z" for j in block)
                if len(block)==2:
                    vector = sum(legs[j].field=="Z" for j in block)==1
                if vector!=(masses[i]!=masses[i+1]):
                    break
            else:
                yield masses,[np.arange(5) if u==mz else np.array([5]) for u in masses]


def boson_chain(legs,bb,part,f,V,offset,slots):
    data = []
    for i,block in enumerate(bb):
        K = V[i]-offset
        if part=="charged":
            T = nb.charged_link(legs,block,K)
            count = sum(legs[j].field!="h" for j in block)
            T *= (2*ch.species64(f)[2])**count
        else:
            T = weak.neutral_link(legs,block,K)
        T[:,1:] *= -1
        data.append(np.take(np.take(T,slots[i+1],axis=-2),slots[i],axis=-1))
    if len(data)==2:
        return np.einsum("ajlc,bick->bajilk",data[1],data[0])
    if data:
        return data[0]
    return np.eye(len(slots[0]))


def proper(moments,legs,f,p,r,p2,r2,rotate,part):
    """Direct amplitude, proper vertex or self-energy, with 2, 1 or 0 fields."""
    n = len(legs)
    inner = ch.partners[f] if part=="charged" else f
    m = ch.species64(inner)[0]
    result = empty(3,*[len(h.pol) for h in legs])
    left,right = ends(part,f)
    for ff,bb in nu.configurations(legs):
        if part=="massless" and bb:
            continue
        if not m and any(legs[i].field!="Z" for i in ff):
            continue
        nf,nv = len(ff),len(bb)
        U,V = [np.zeros(4)],[r]
        for j in ff:
            U.append(U[-1]+legs[j].p)
        for block in bb:
            V.append(V[-1]+nb.group_legs(legs,block)[0])
        shifts = tuple(tuple(x) for x in U+[-h for h in reversed(V)])
        ext = (*[legs[j].inv for j in ff],p2,*[nb.group_legs(legs,t)[1] for t in reversed(bb)],r2)
        for vector_masses,slots in boson_paths(legs,bb,part,f):
            masses = (*([m]*(nf+1)),*reversed(vector_masses))
            offset,table = moments.shifted(shifts,ext,masses,rotate)
            I = table[(slice(None),*(slice(None),)*(1+nf+nv),*(0,)*(2-nf-nv))]
            boson = boson_chain(legs,bb,part,f,V,offset,slots)
            if not boson.any():
                continue
            kernel = np.tensordot(I,boson,axes=(tuple(range(nf+2,nf+2+nv)),tuple(range(nv,2*nv))))
            P = fermion_chain(legs,ff,inner,U,offset)
            A,B = left[slots[-1]],right[slots[0]]
            Q = kernel.reshape(3,5**(nf+1),-1,len(A),len(B))
            # The two weak chiralities and two spinor indices stay separate.
            def contract(Q):
                return np.einsum("macik,ujyml,xjcdkp,ldbpr->uxyabir",A,Q,P,B,optimize=True)
            value = contract(Q)
            if n<2:
                # Local D-dimensional pieces in the spin contractions.
                vector = (slots[-1][:,None]<4)&(slots[0][None,:]<4)
                mask = np.ones_like(vector,float)
                if n==0:
                    mask = vector.astype(float)
                elif nf==0:
                    mask = vector.astype(float)
                else:
                    mask += vector
                    if legs[0].field=="h":
                        mask *= .5
                local = contract(Q[:1]*mask)[0]
                if n==0:
                    local[...,0,1,:,:] *= .5
                    local[...,1,0,:,:] *= .5
                value[1] -= local
            labels = [*ff,*[j for t in bb for j in t]]
            dims = [len(legs[j].pol) for j in labels]
            value = value.reshape(3,*dims,2,2,2,2)
            result += value.transpose([0,*[labels.index(j)+1 for j in range(n)],*range(n+1,n+5)])
    return C*result


def expand(x):
    return np.r_[x,0j]


def times(x,y):
    return np.asarray(x).reshape((-1,)+(1,)*np.ndim(y))*y


@lru_cache(None)
def mixed(moments,s):
    legs = [nb.Leg(t,sign*sqrt(s)*weak.one[0],s,weak.one[1:2]) for sign,t in ((1,"A"),(-1,"Z"))]
    value = sum(weak.trace(moments,legs,groups,True)[:,0,0] for groups in (((0,),(1,)),((0,1),)))
    model = ch.common(1)[0]
    S = ew.mp.mpf(s)
    for f,(m,Q,t) in ch.species.items():
        if m:
            a = m*m
            B = model.bubble(S,a,a).value
            V = 4*ch.colors[f]*ew.C*ew.e**2/3*((S+2*a)*B-2*a*model.log(a)-S/3)
            value += weak.as_array(V*Q*(t/2-Q*ew.sw**2)/(ew.sw*ew.cw))
    return expand(value)


@lru_cache(None)
def longitudinal(moments,s):
    legs = [nb.Leg("Z",sign*sqrt(s)*weak.one[0],s,weak.one[:1]) for sign in (1,-1)]
    value = -sum(weak.trace(moments,legs,groups,c)[:,0,0] for groups,c in
                 product((((0,),(1,)),((0,1),)),(False,True)))
    model = ch.common(1)[0]
    S = ew.mp.mpf(s)
    for f,(m,Q,t) in ch.species.items():
        if m:
            B = model.bubble(S,m*m,m*m).value
            value -= weak.as_array(B*2*ch.colors[f]*ew.C*ew.z*m*m/ew.vev**2)
    return expand(value)


@lru_cache(None)
def potential(moments):
    """Higgs cubic parameter variation, including the tadpole contribution."""
    leg = nb.Leg("h",np.zeros(4),0.,weak.one[:1])
    tad = sum(weak.trace(moments,[leg],((0,),),c)[:,0] for c in (True,False))
    model = ch.common(1)[0]
    for f,(m,Q,t) in ch.species.items():
        if m:
            tad -= weak.as_array(4*ch.colors[f]*ew.C*m*m*model.A(m*m)/ew.vev)
    return expand((weak.self_energy(moments,"h",h).real-tad.real/v)/h)


@lru_cache(None)
def constants(moments):
    dg,dz,ZZ,HH = map(expand,weak.shifts(moments))
    ct = ch.common(1)[1]
    de,ds = [ch.ct_array(ct[t]) for t in ("de_over_e","ds_over_s")]
    return dict(g=dg,z=dz,h=expand(weak.self_energy(moments,"h",h).real),
                ZZ=ZZ,HH=HH,v=dz/(2*z)-dg,e=de,s=ds,az=-mixed(moments,z).real/z,
                cubic=potential(moments))


@lru_cache(None)
def field_shifts(f,part):
    m,Q,t = ch.species[f]
    if part!="massless":
        ew.fermions[f] = (m,ch.species[ch.partners[f]][0],Q,t)
        dm,L,R = ew.external(f,"F")
        return tuple(expand(weak.as_array(x) if part=="absorptive" else weak.as_array(x).real) for x in (dm/m,L,R))
    dm,w = ch.massless_shifts(m,(ew.e*Q)**2,1)
    return tuple(ch.ct_array(x) for x in (dm,w,w))


def wave(A,L,R):
    return times(L,A*np.array([[1.,.5],[.5,0.]])[:,:,None,None])+times(R,A*np.array([[0.,.5],[.5,1.]])[:,:,None,None])


def variation(moments,leg,f,part,external):
    V = vertex(leg.field,f,leg.pol)
    dm,_,_ = field_shifts(f,part)
    if part=="massless":
        return times(dm,V) if leg.field=="h" else times(np.zeros(3),V)
    t = constants(moments)
    if leg.field=="A":
        return times(np.zeros(3) if external else t["e"],V)
    if leg.field=="h":
        return times(dm-t["v"]+external*t["HH"]/2,V)
    return (times(t["g"]+external*t["ZZ"]/2,V)
            +times(-2*sw/cw*t["s"]+external*t["az"],vertex("A",f,leg.pol)))


def loop_end(moments,legs,event,p,r,p2,r2,part,rotate):
    def core(name):
        return proper(moments,legs,event.field,p,r,p2,r2,rotate,name)
    if part!="massless":
        return core("charged")+core("neutral")
    return core("massless")


def corrected(moments,leg,event,p,r,p2,r2,part,rotate,external=True):
    return (loop_end(moments,[leg],event,p,r,p2,r2,part,rotate)
            +variation(moments,leg,event.field,part,external))


def decays(moments):
    """Before crossing, repeat the independently recorded h and Z pole checks."""
    with (here.parent/"charged-decay-reference"/"reference.csv").open() as stream:
        rows = {(r["parent"],r["field"],int(r["h1"]),int(r["h2"])):r
                for r in csv.DictReader(stream) if r["group"]=="ew" and float(r["mu"])<1.5*mz}
    errors = []
    for name,f in product(("Z","h"),"emludscb"):
        E = mz if name=="Z" else mh
        event = Event("AA",E,1.,f)
        d = event.m**2
        h0 = nb.Leg(name,event.p-event.r,E*E,np.eye(4)[1:] if name=="Z" else np.eye(4)[:1])
        B = vertex(name,f,h0.pol)
        V = []
        for sector in ("weak","massless"):
            _,L,R = field_shifts(f,sector)
            V.append(corrected(moments,h0,event,event.p,event.r,d,d,sector,False)+wave(B,L,R))
        tree,loop = event.contract(B),event.contract(sum(V))
        err = []
        for i,j in product(range(2),repeat=2):
            key = (name,f,2*i-1,2*j-1)
            if key in rows:
                row = rows[key]
                y = np.array([0.,complex(float(row["re"]),float(row["im"])),complex(float(row["ir_re"]),float(row["ir_im"]))])
                X = tree[:,i,j]/np.linalg.norm(tree[:,i,j])
                err.append(abs(loop[:,:,i,j]-np.outer(y,X)).max())
        errors.append(max(err)/np.linalg.norm(tree))
        print("decay",name,f,errors[-1],flush=True)
    return max(errors)


@lru_cache(None)
def source_vertex(moments,name,E,source,rotate):
    """Loop-corrected three-boson source before the s-channel projectors."""
    event = nb.Event(name+"AA",E,.0)
    leg = nb.Leg(source,np.array([-E,0.,0.,0.]),E*E,
                 np.eye(4)[:1] if source=="h" else np.eye(4))
    legs = (*event.legs[:2],leg)
    kind = name+source
    if sorted(kind)==sorted("ZhZ"):
        labels = [i for i,k in enumerate(kind) if k=="Z"]
        order = (labels[0],kind.index("h"),labels[1])
        value = weak.hzz_vertex(moments,[legs[j] for j in order],rotate)
        value = value.transpose([0,*[order.index(j)+1 for j in range(3)]])
    else:
        value = nb.subprocess(moments,legs,rotate)[0].sum(axis=0)
        if kind=="hhh":
            # Three possible positions for the mass, both chiralities
            # and both orientations. The angular product contributes -1/2.
            value[1] += 12*C*sum(nb.color[f]*m**4/v**3 for f,m in nb.masses.items())
            for groups in nb.partitions(legs,False):
                value += weak.trace(moments,legs,groups,False,rotate)
    return np.concatenate([value,np.zeros_like(value[:1])])


def pair_legs(B,A):
    """Each factor carries one polarization index."""
    return compose(B[...,None,:,:,:,:,:],A[..., :,None,:,:,:,:])


def chains(moments,event,part,rotate):
    p,r,m,f = event.p,event.r,event.m,event.field
    d = m*m
    tree = empty(*event.shape)
    loop = -loop_end(moments,event.legs,event,p,r,d,d,part,rotate)
    dm,_,_ = field_shifts(f,part)
    mass = empty()
    mass[0,1] = mass[1,0] = m*b.identity
    for i,j in permutations(range(2)):
        a,c = event.legs[i],event.legs[j]
        k = r+a.p
        t = b.dot(k,k)
        S = inverse(k,m)
        A,B = vertex(a.field,f,a.pol),vertex(c.field,f,c.pol)
        def order(X):
            return X.swapaxes(-5,-6) if i else X
        tree -= order(pair_legs(B,compose(S,A)))
        X = corrected(moments,a,event,k,r,t,d,part,rotate)
        Y = corrected(moments,c,event,p,k,d,t,part,rotate)
        T = loop_end(moments,[],event,k,k,t,t,part,rotate)+times(dm,mass)
        delta = pair_legs(Y,compose(S,A))+pair_legs(B,compose(S,X))
        delta += pair_legs(B,compose(compose(S,compose(T,S))[:,None],A))
        loop -= order(delta)
    return tree,loop


def annihilation(moments,event,part,rotate):
    tree = empty(*event.shape)
    loop = empty(3,*event.shape)
    name,E,f = event.name,event.E,event.field
    s = E*E
    a,c = event.legs
    t = constants(moments)
    sh,sz = s-h,s-z
    J = {}
    transitions = {"A":np.array([0.,1/s,1/s,1/s]),"Z":np.array([1/z,1/sz,1/sz,1/sz]),
                   "h":np.array([1/sh])}
    # Minus the transverse propagator and plus the scalar propagator.
    for source in ("A","Z","h"):
        pol = np.eye(4)[:1] if source=="h" else np.eye(4)
        J[source] = vertex(source,f,pol)
        if part!="massless":
            V = source_vertex(moments,name,E,source,rotate)
            loop += np.einsum("zabi,i,ijkmn->zabjkmn",V,transitions[source],J[source])
    if name not in ("ZZ","Zh","hh"):
        return tree,loop

    if name=="ZZ":
        source = "h"
        U = 2*z/v*b.dot(a.pol,c.pol)[:,:,None]
        ct = t["z"]/z-t["v"]+t["ZZ"]
    elif name=="Zh":
        source = "Z"
        U = 2*z/v*(a.pol*b.metric)[:,None,:]
        ct = t["z"]/z-t["v"]+(t["ZZ"]+t["HH"])/2
    else:
        source = "h"
        U = np.array([[[-3*h/v]]])
        ct = t["cubic"]-t["v"]+t["HH"]
    W = U*transitions[source]
    tree += np.einsum("abi,ijkmn->abjkmn",W,J[source])
    pol = np.eye(4)[:1] if source=="h" else np.eye(4)
    leg = nb.Leg(source,event.p-event.r,s,pol)
    d = event.m**2
    X = corrected(moments,leg,event,event.p,event.r,d,d,part,rotate,False)
    loop += np.einsum("abi,zijkmn->zabjkmn",W,X)
    if part!="massless":
        loop += times(ct,tree)
        proper_s = expand(weak.self_energy(moments,source,s,rotate))
        if source=="h":
            loop -= times((proper_s-t["h"])/sh,tree)
        else:
            # Time and spatial components have different pole factors.
            L = np.einsum("ab,ijkm->abijkm",W[:,:,0],J["Z"][0])
            mix = np.einsum("abi,ijkmn->abjkmn",W,J["A"])
            loop -= times((proper_s-t["z"])/sz,tree-L)
            loop += times((longitudinal(moments,s)-t["z"])/z,L)
            loop -= times(mixed(moments,s)/s,mix)
    return tree,loop


def virtual(moments,event,rotate=False,absorptive=False):
    sectors = []
    for part in (("absorptive" if absorptive else "weak"),"massless"):
        A,U = chains(moments,event,part,rotate)
        B,V = annihilation(moments,event,part,rotate)
        _,L,R = field_shifts(event.field,part)
        tree = A+B
        sectors.append(event.contract(U+V+wave(tree,L,R)))
    return event.contract(tree),sectors[0]+sectors[1],sectors[1]*(CFgs2/(e*event.Q)**2)


def controls(event,B,V,qcd):
    m,E = event.m,event.E
    a = E**2/(2*m*m)-1
    L = (acosh(a)-1j*pi)/sqrt(1-1/a**2)
    soft = 2*C*(CFgs2 if qcd else (e*event.Q)**2)*(L-1)*B
    norm = np.linalg.norm(B)
    ward = max((abs(np.take(V,axis.index("q"),axis=k+1)).max() for k,axis in enumerate(event.labels)
                if "q" in axis),default=0.)
    return np.array([abs(V[0]).max(),abs(V[2]-soft).max(),ward])/norm


def circular(event,values):
    if values.ndim==4:
        return b.helicity(event,values)
    frames = [b.helicity(event,A) for A in values]
    return frames[0][0],np.array([A for _,A in frames])


def save(rows,name,labels):
    with name.open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(("process field energy cosine mu "+labels+" h3 h4 sector born_re born_im ir_re ir_im re im").split())
        writer.writerows(rows)


def amplitudes(rows,event,sector,B,V,axes):
    for spins in product(*axes):
        if "q" in spins:
            continue
        idx = tuple(a.index(h0) for a,h0 in zip(axes,spins))
        for i,j in product(range(2),repeat=2):
            t = B[(*idx,i,j)]
            _,val,ir = V[(slice(None),*idx,i,j)]
            rows.append([event.name,event.field,event.E,event.z,mz,*spins,2*i-1,2*j-1,sector,
                         t.real,t.imag,ir.real,ir.imag,val.real,val.imag])


def generate(folder,output):
    moments = Integrals(folder)
    if decays(moments)>1.e-11:
        raise ArithmeticError("Two-body decay check failed")
    rows,circ,top,ward,checks = [],[],[],[],[]
    for name,f,(energy,x) in product(names,flavors,b.grid):
        E = 400. if f=="t" and energy==300. else energy
        event = Event(name,E,x,f)
        B,V,G = virtual(moments,event)
        other = virtual(moments,event,True)
        if not np.isfinite(B).all() or not np.isfinite(V).all() or not np.isfinite(G).all():
            raise ArithmeticError("Invalid amplitude")
        labels,T = circular(event,B)
        norm = np.linalg.norm(T)
        if not norm:
            raise ArithmeticError("No Born amplitude")
        route = max(abs(v-u).max() for v,u in zip((B,V,G),other))/norm
        physical = np.vdot(T,T).real
        for sector,virtual_terms in (("ew",V),("qcd",G)):
            if sector=="qcd" and ch.colors[f]==1:
                continue
            amplitudes(rows,event,sector,B,virtual_terms,event.labels)
            _,values = circular(event,virtual_terms)
            amplitudes(circ,event,sector,T,values,labels)
            uv,ir,gauge = controls(event,B,virtual_terms,sector=="qcd")
            if f=="t" and sector=="ew":
                _,D,_ = virtual(moments,event,absorptive=True)
                _,diag = circular(event,D)
                amplitudes(top,event,sector,T,diag,labels)
                a,u,test = controls(event,B,D,False)
                shift = np.max(abs((T.conj()*(values[1]-diag[1])).real))/physical
                if "A" in name:
                    ward.append([name,E,x,mz,gauge,test,shift])
                checks.append([a,u,test,shift])
                gauge = test
            checks.append([uv,ir,gauge,route])
        pair = np.prod([len(y) for y in labels])
        _,values = circular(event,V)
        interference = 2*np.vdot(T,values[1])*ch.colors[f]/pair
        print(name,f,E,"avg",physical*ch.colors[f]/pair,interference,
              "controls",*checks[-1],flush=True)
        if max(checks[-1])>2.e-8:
            raise ArithmeticError("Numerical consistency failed")
    worst = np.max(checks,axis=0)
    print(len(rows),"coefficients, maxima UV, IR, Ward, routing or dispersive shift",*worst)
    if np.max(worst)>2.e-8 or not np.isfinite(worst).all():
        raise ArithmeticError("Independent checks failed")
    if (len(rows),len(circ),len(top),len(ward))!=(4500,4500,300,9):
        raise ArithmeticError(("Missing probes",len(rows),len(circ),len(top),len(ward)))
    save(rows,output/"reference.csv","p1 p2")
    save(circ,output/"circular.csv","h1 h2")
    save(top,output/"complex-top.csv","h1 h2")
    with (output/"ward.csv").open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow("process energy cosine mu real_prescription complex_prescription real_interference_change".split())
        writer.writerows(ward)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
