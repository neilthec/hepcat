#!/usr/bin/env python3
"""Independent two-spinor Feynman amplitudes with incident W and outgoing fermions."""
import argparse
import csv
from functools import lru_cache
from itertools import product,permutations
from math import sqrt,acosh,pi
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"charged-boson-reference"))
import pairs as vectors

m,nb,b,weak = vectors.m,vectors.nb,vectors.b,vectors.weak
ch,nu = m.ch,m.nu
e,v,sw,w,z,mz,mw,C = m.e,m.v,m.sw,vectors.w,m.z,m.mz,m.mw,m.C
times,empty,compose,pair_legs = m.times,m.empty,m.compose,m.pair_legs
channels = (*product(("W+","W-"),("A","Z","h")),("W+","W-"))
uppers = ("ne","nm","nl","u","c","t")
flavors = (*uppers,"e","m","l","d","s","b")
species = {f:ch.species64(f) for f in flavors}
qcd2 = m.CFgs2


def incident(pair,E,x):
    temp = vectors.Event(pair,E,x)
    a = (E*E+w-b.mass[pair[1]]**2)/(2*E)
    k = sqrt(a*a-w)
    for j,energy in enumerate((a,E-a)):
        sign = (-1)**j
        p = np.array([energy,0.,0.,sign*k])
        pol = temp.legs[j].pol.copy()
        if "L" in temp.labels[j]:
            pol[2] = np.array([k,0.,0.,sign*energy])/b.mass[pair[j]]
        if "q" in temp.labels[j]:
            pol[2] = p/energy
        temp.legs[j] = temp.legs[j]._replace(p=p,pol=pol)
    return temp


class Event:
    def __init__(self,pair,field,E,z):
        parent = incident(pair,E,z)
        self.name = "".join(pair)
        self.reverse = pair[0]=="W-"
        self.field = field.capitalize() if self.reverse else field
        self.legs = parent.legs[:2]
        self.labels,self.shape = parent.labels[:2],parent.shape[:2]
        self.E,self.z = E,z
        self.a,self.d = (field,field) if pair[-1]=="W-" else (field,ch.partners[field])
        if self.reverse:
            self.a,self.d = self.d,self.a
        self.mass,self.other = species[self.a][0],species[self.d][0]
        A,B = self.mass,self.other
        P = (E*E+A*A-B*B)/(2*E)
        K = sqrt(P*P-A*A)
        n = np.array([sqrt(1-z*z),0.,z])
        if self.reverse:
            n *= -1
        self.p = np.array([P,*(K*n)])
        self.r = np.array([P-E,*(K*n)])
        self.bra = np.array(ch.ref.external(P,A,z)[0])
        self.ket = np.array(ch.ref.external(E-P,B,z)[1])
        if self.reverse:
            rotation = np.array([[0.,-1.],[1.,0.]])
            self.bra,self.ket = rotation@self.bra,rotation@self.ket
        self.colored = ch.colors[field]==3

    def contract(self,A):
        values = np.einsum("aim,...abij,bjn->...mn",self.bra.conj(),A,self.ket)
        return values.swapaxes(-1,-2) if self.reverse else values


def step(flavor,Q):
    if Q==0:
        return flavor
    if 2*species[flavor][2]+Q!=0:
        return None
    return ch.partners[flavor]


def action(leg,flavor):
    if not leg.field.startswith("W"):
        return m.vertex(leg.field,flavor,leg.pol)
    V = empty(len(leg.pol))
    V[:,0,0] = m.gw*m.spinor(leg.pol)
    return V


@lru_cache(None)
def endpoint(f,i,left,qcd):
    """A physical weak field, its companion scalar and the two chiral couplings."""
    if i<2:
        A,B = m.ends("charged",f)
        P = (A if left else B)[:5]
        P[4] *= 2*species[f][2]
        return P
    if i==3:
        A,B = m.ends("massless",f)
        return (A if left else B)[:4]/(e*species[f][1] if qcd else 1.)
    A,B = m.ends("neutral",f)
    return (A if left else B)[:5] if i==2 else (A if left else B)[5:]


def f_chain(legs,path,route,offset,U):
    result = empty(1,5)
    for i,j in product((0,1),repeat=2):
        result[0,:,i,j] = nu.right_edge(offset,species[path[0]][0],j,i)
    for k,j in enumerate(route,1):
        V = action(legs[j],path[k])
        edge = empty(5)
        for l,r in product((0,1),repeat=2):
            edge[:,l,r] = nu.right_edge(offset+U[k],species[path[k]][0],r,l)
        X = compose(edge[None],V[:,None])
        result = compose(X[None,:,None],result[:,None,:,None]).reshape(len(result)*len(V),-1,2,2,2,2)
    return result


physical = [slice(s.start,s.stop-int(j!=4)) for j,s in enumerate(vectors.slots)]


def b_chain(legs,groups,path,offset,V):
    data = []
    for j,group in enumerate(groups):
        T = vectors.quantum(legs,group,V[j]-offset)
        T[:,1:] *= -1
        data.append(T[:,:,physical[path[j+1]],physical[path[j]]])
    if len(data)==2:
        return np.einsum("ajlc,bick->bajilk",data[1],data[0])
    if data:
        return data[0]
    sl = physical[path[0]]
    return np.eye(sl.stop-sl.start)


def paths(legs,ff,bb,a,d,qcd):
    if qcd and bb:
        return
    for j in ([3] if qcd else range(5)):
        first = step(d,-vectors.charge[j])
        if first is None:
            continue
        fs = [first]
        for k in ff:
            f = step(fs[-1],vectors.charge[vectors.index[legs[k].field]])
            if not f:
                break
            fs.append(f)
        else:
            options = [[j]]
            for group in bb:
                Q = sum(vectors.charge[vectors.index[legs[k].field]] for k in group)
                options = [[*path,l] for path in options for l in range(5)
                           if vectors.charge[l]==vectors.charge[path[-1]]+Q]
            for bs in options:
                if step(fs[-1],vectors.charge[bs[-1]])==a:
                    yield fs,bs


@lru_cache(1500)
def tensors(moments,shifts,ext,masses,rotate,photon):
    offset,raw = nu.Integrals.opened(moments,shifts,ext,masses,rotate)
    I = np.zeros((3,5,5,5),complex)
    I[:2] = raw
    if photon and len(masses)>2:
        moments.select(1.)
        try:
            _,other = nu.Integrals.opened.__wrapped__(moments,shifts,ext,masses,rotate)
        finally:
            moments.select(0.)
        I[2] = other[1]-raw[1]
    return offset,I


def proper(moments,legs,a,d,p,r,p2,r2,rotate,qcd):
    n = len(legs)
    result = empty(3,*[len(h.pol) for h in legs])
    for ff,bb in nu.configurations(legs):
        nf,nv = len(ff),len(bb)
        U,V = [np.zeros(4)],[r]
        for j in ff:
            U.append(U[-1]+legs[j].p)
        for block in bb:
            V.append(V[-1]+nb.group_legs(legs,block)[0])
        shifts = tuple(tuple(x) for x in U+[-h for h in reversed(V)])
        ext = (*[legs[j].inv for j in ff],p2,*[nb.group_legs(legs,t)[1] for t in reversed(bb)],r2)
        for fs,bs in paths(legs,ff,bb,a,d,qcd):
            A,B = endpoint(a,bs[-1],True,qcd),endpoint(d,bs[0],False,qcd)
            if not A.any() or not B.any():
                continue
            masses = (*[species[f][0] for f in fs],*[vectors.M[j] for j in reversed(bs)])
            offset,table = tensors(moments,shifts,ext,masses,rotate,3 in bs)
            I = table[(slice(None),*(slice(None),)*(1+nf+nv),*(0,)*(2-nf-nv))]
            boson = b_chain(legs,bb,bs,offset,V)
            if not boson.any():
                continue
            kernel = np.tensordot(I,boson,axes=(tuple(range(nf+2,nf+2+nv)),tuple(range(nv,2*nv))))
            P = f_chain(legs,fs,ff,offset,U)
            Q = kernel.reshape(3,5**(nf+1),-1,len(A),len(B))
            def contract(Q):
                return np.einsum("macik,ujyml,xjcdkp,ldbpr->uxyabir",A,Q,P,B,optimize=True)
            value = contract(Q)
            if n<2:
                vector = ((np.arange(len(A))[:,None]<4)&(np.arange(len(B))[None,:]<4)
                          &(bs[-1]!=4)&(bs[0]!=4))
                if nf==0:
                    mask = vector.astype(float)
                else:
                    mask = 1.+vector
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
    return C*(qcd2 if qcd else 1.)*result

@lru_cache(None)
def fermion_shifts(moments,f,qcd):
    mass,Q,_ = ch.species[f]
    if not mass:
        L = m.expand(weak.neutrino_shift(moments,ch.partners[f],False))
        return np.zeros(3),L,np.zeros(3)
    if qcd:
        D,Z = map(ch.ct_array,ch.massless_shifts(mass,qcd2,1))
        return D,Z,Z
    pieces = zip(m.field_shifts(f,"weak"),m.field_shifts(f,"massless"))
    return tuple(X+Y for X,Y in pieces)


@lru_cache(None)
def top_phase():
    mass,Q,t = ch.species["t"]
    m.ew.fermions["t"] = (mass,ch.species["b"][0],Q,t)
    f,u = [np.array([complex(x.finite) for x in m.ew.external("t",g)]) for g in ("F","U")]
    assert abs(f[0].imag-u[0].imag)<1.e-12 and abs(f[2].imag-u[2].imag)<1.e-12
    return f.imag/np.array([float(mass),1.,1.]),(f-u).imag


def countervertex(moments,leg,a,qcd):
    t = vectors.wave(moments)
    V = action(leg,a)
    if leg.field=="h":
        shift = fermion_shifts(moments,a,qcd)[0]-(0 if qcd else t["v"])
    elif qcd:
        shift = np.zeros(3)
    elif leg.field=="A":
        shift = t["e"]
    elif leg.field=="Z":
        return times(t["g"],V)+times(-2*sw/m.cw*t["s"],m.vertex("A",a,leg.pol))
    else:
        shift = t["e"]-t["s"]
    return times(shift,V)


def vertex(moments,leg,a,d,p,r,p2,r2,rotate,qcd):
    return (proper(moments,[leg],a,d,p,r,p2,r2,rotate,qcd)
            +countervertex(moments,leg,a,qcd))


def chains(moments,event,legs,rotate,qcd,tree_only):
    p,r,a,d = event.p,event.r,event.a,event.d
    p2,r2 = event.mass**2,event.other**2
    tree = empty(*event.shape)
    loop = empty(3,*event.shape)
    dx = empty(*event.shape)
    if not tree_only:
        loop -= proper(moments,legs,a,d,p,r,p2,r2,rotate,qcd)
    for i,j in permutations(range(2)):
        first,last = legs[i],legs[j]
        f = step(d,vectors.charge[vectors.index[first.field]])
        if f is None or step(f,vectors.charge[vectors.index[last.field]])!=a:
            continue
        k = r+first.p
        s,M = b.dot(k,k),species[f][0]
        S = m.inverse(k,M)
        A,B = action(first,f),action(last,a)
        def order(X):
            return X.swapaxes(-5,-6) if i else X
        def mass_shift(H):
            return pair_legs(B,compose(compose(S,compose(H,S))[...,None,:,:,:,:],A))
        born = order(pair_legs(B,compose(S,A)))
        tree -= born
        if tree_only:
            continue
        H = empty()
        H[0,1] = H[1,0] = M*b.identity
        X = vertex(moments,first,f,d,k,r,s,r2,rotate,qcd)
        Y = vertex(moments,last,a,f,p,k,p2,s,rotate,qcd)
        T = proper(moments,[],f,f,k,k,s,s,rotate,qcd)+times(fermion_shifts(moments,f,qcd)[0],H)
        loop -= order(pair_legs(Y,compose(S,A))+pair_legs(B,compose(S,X))+mass_shift(T))
        if not qcd:
            # Differentiate every Yukawa and exchanged mass that actually
            # carries the top. The external spinors are held fixed.
            if f=="t":
                dx -= order(mass_shift(H))
            if (first.field=="h" and f=="t") or (last.field=="h" and a=="t"):
                dx -= born
    return tree,loop,dx


@lru_cache(120)
def source(moments,pair,E,x,rotate):
    legs = incident(pair,E,x).legs[:2]
    q = np.array([E,0.,0.,0.])
    s = E*E
    terms = []
    t = vectors.wave(moments)
    for i in vectors.channels_for(legs):
        leg = nb.Leg(i,-q,s,vectors.one[:1] if i=="h" else vectors.one)
        bare,ct = vectors.shifted_tree([*legs,leg],t)
        K = vectors.transition(q,s,i)
        V = vectors.proper(moments,[*legs,leg],rotate)
        X = -np.einsum("abi,ij->abj",bare,K)
        U = -np.einsum("tabi,ij->tabj",V+ct,K)
        if bare.any():
            Y = vectors.dressed(moments,q,s,i,vectors.conjugate[i],t,rotate)
            U -= np.einsum("abi,tij->tabj",bare,Y)
        if i in ("A","Z"):
            other = "Z" if i=="A" else "A"
            B = vectors.tree_vertex([*legs,leg._replace(field=other)])
            if B.any():
                U -= np.einsum("abi,tij->tabj",B,vectors.dressed(moments,q,s,other,i,t,rotate))
        # Isolate the exchanged W mass variation for the Ward test.
        dw = np.zeros_like(X,dtype=complex)
        if i.startswith("W"):
            change = (K+np.outer(q,q)/w**2)/(s-w)
            dw = -np.einsum("abi,ij->abj",bare,change)
        final = leg._replace(field=vectors.conjugate[i],p=q)
        terms.append((final,X,U,dw))
    return terms


def annihilation(moments,event,legs,rotate,qcd,tree_only):
    p,r,a,d = event.p,event.r,event.a,event.d
    p2,r2 = event.mass**2,event.other**2
    pair = tuple(leg.field for leg in legs)
    tree = empty(*event.shape)
    loop = empty(3,*event.shape)
    dt,dw = empty(*event.shape),empty(*event.shape)
    def link(B,J):
        return np.einsum("...abi,...ijkmn->...abjkmn",B,J)
    if tree_only:
        s = event.E**2
        q = np.array([event.E,0.,0.,0.])
        for i in vectors.channels_for(legs):
            leg = nb.Leg(i,-q,s,vectors.one[:1] if i=="h" else vectors.one)
            B = vectors.tree_vertex([*legs,leg])
            K = vectors.transition(q,s,i)
            J = action(leg._replace(field=vectors.conjugate[i]),a)
            tree -= link(np.einsum("abi,ij->abj",B,K),J)
        return tree,loop,dt,dw
    for leg,X,U,change in source(moments,pair,event.E,event.z,rotate):
        A = action(leg,a)
        T = link(X,A)
        tree += T
        if not qcd:
            loop += link(U,A)
            dw += link(change,A)
            if leg.field=="h" and a=="t":
                dt += T
        if X.any():
            loop += link(X,vertex(moments,leg,a,d,p,r,p2,r2,rotate,qcd))
    return tree,loop,dt,dw


def endpoint_wave(T,L,R,M,N):
    shape = (2,2,1,1)
    first = np.array([[1.,1.],[0.,0.]]).reshape(shape)
    return (times(L,T*first)+times(R,T*(1-first))+
            times(M,T*first.swapaxes(0,1))+times(N,T*(1-first.swapaxes(0,1))))/2


def evaluate(moments,event,rotate=False,qcd=False):
    legs = event.legs
    t = vectors.wave(moments)
    A,X,df = chains(moments,event,legs,rotate,qcd,False)
    B,Y,dy,dw = annihilation(moments,event,legs,rotate,qcd,False)
    T = A+B
    L,R = fermion_shifts(moments,event.a,qcd)[1:]
    M,N = fermion_shifts(moments,event.d,qcd)[1:]
    V = X+Y+endpoint_wave(T,L,R,M,N)
    transfer = empty(*event.shape)
    top = empty(*event.shape)
    if not qcd:
        for i,k in enumerate(legs):
            V += times(t[k.field[0].upper()*2]/2,T)
            if k.field=="Z":
                copy = list(legs)
                copy[i] = k._replace(field="A")
                F = chains(moments,event,copy,rotate,qcd,True)[0]
                G = annihilation(moments,event,copy,rotate,qcd,True)[0]
                V += times(t["az"],F+G)
        d,delta = top_phase()
        def top_wave(data):
            A,B = data[1:]
            return endpoint_wave(T,*[1j*x*(k=="t") for k in (event.a,event.d) for x in (A,B)])[0]
        transfer = top_wave(delta)
        top = top_wave(d)+1j*d[0]*(df+dy)
        dw *= 1j*vectors.propagator_corrections(moments,"W+","W-",w,False)[0][1].imag
    return tuple(event.contract(value) for value in (T,V,transfer,top,dw))

def soft(event,qcd):
    if qcd:
        legs = [(event.p,event.mass,1.),(-event.r,event.other,-1.)]
    else:
        legs = [(L.p,mw,vectors.charge[vectors.index[L.field]]) for L in event.legs if L.field.startswith("W")]
        for p,f,a in ((-event.p,event.a,-1.),(event.r,event.d,1.)):
            if species[f][0]:
                legs.append((p,species[f][0],a*species[f][1]))
    if abs(sum(q for _,_,q in legs))>1.e-12:
        raise ArithmeticError("Charge conservation")
    value = -sum(q*q for _,_,q in legs)/2
    for j,(p,M,Q) in enumerate(legs):
        for r,N,T in legs[:j]:
            t = b.dot(p,r)/(M*N)
            value -= Q*T*(acosh(abs(t))-1j*pi*(t>0))/sqrt(1-1/t**2)
    return 2*C*(qcd2 if qcd else e*e)*value


def allowed(event):
    first = [1] if event.field.startswith("N") else [-1] if event.field.startswith("n") else [-1,1]
    second = [1] if first==[-1] and event.name=="W+W-" else [-1,1]
    return first,second


def append(rows,event,sector,B,V,labels):
    spins = allowed(event)
    for key in np.ndindex(B.shape):
        axes = [axis[i] for axis,i in zip(labels,key[:2])]
        s,t = (2*k-1 for k in key[2:])
        if "q" in axes or s not in spins[0] or t not in spins[1]:
            continue
        values = [B[key],V[2][key],V[1][key]]
        rows.append([event.name,event.field,event.E,event.z,mz,*axes,s,t,sector,
                     *[r for x in values for r in (x.real,x.imag)]])


def compare(moments,event,qcd,check_route=True):
    B,V,U,dt,dw = evaluate(moments,event,False,qcd)
    labels,T = m.circular(event,B)
    _,loop = m.circular(event,V)
    norm = np.linalg.norm(T)
    if not norm or not np.isfinite(loop).all():
        raise ArithmeticError("Nonfinite point")
    uv = abs(loop[0]).max()/norm
    ir = abs(loop[2]-soft(event,qcd)*T).max()/norm
    real = vectors.ward(event,V[1])/norm
    ward = vectors.ward(event,V[1]+dt+dw)/norm
    zero = 0.
    spins = allowed(event)
    for i,j in product(range(2),repeat=2):
        if (2*i-1) not in spins[0] or (2*j-1) not in spins[1]:
            zero = max(zero,abs(T[...,i,j]).max()/norm,abs(loop[...,i,j]).max()/norm)
    dR = abs((T.conj()*m.circular(event,dt+dw)[1]).real).max()/norm**2
    route = abs(evaluate(moments,event,True,qcd)[1]-V).max()/norm if check_route else 0.
    errors = [uv,ir,zero,vectors.ward(event,B)/norm,ward,dR,route]
    return (B,V,U,dt,dw),(T,loop,labels),real,errors

def cp_check(rows):
    positive = {}
    worst = 0.
    for process,field,E,x,mu,h1,h2,h3,h4,sector,*values in rows:
        if process=="W+W-":
            continue
        key = (process[-1],field.lower(),E,sector)
        if process.startswith("W+"):
            positive[(*key,h1,h2,h3,h4)] = np.array(values)
        else:
            expected = positive[(*key,-h1,-h2,-h3,-h4)]
            phase = -h3*h4*(-1)**(int(h1==0)+int(h2==0 and process[-1]=="Z"))
            worst = max(worst,np.max(abs(np.array(values)-phase*expected)))
    return worst


def generate(folder,output):
    moments = vectors.Integrals(folder)
    rows,circular,complex_top,physical,physical_c,ward,errors = [],[],[],[],[],[],[]
    for pair in channels:
        for E0,x in b.grid:
            for field in (flavors if pair[-1]=="W-" else uppers):
                E = 400. if E0==300. and field=="t" and pair[-1]=="W-" else E0
                event = Event(pair,field,E,x)
                for sector in (("ew","qcd") if event.colored else ("ew",)):
                    qcd = sector=="qcd"
                    linear,circ,raw,checks = compare(moments,event,qcd)
                    B,V,transfer,dt,dw = linear
                    T,loop,labels = circ
                    append(rows,event,sector,B,V,event.labels)
                    append(circular,event,sector,T,loop,labels)
                    if not qcd:
                        if "A" in event.name:
                            ward.append([event.name,event.field,E,x,mz,raw,checks[4],checks[5]])
                        if field=="t":
                            joined = V.copy()
                            joined[1] += transfer
                            append(physical,event,sector,B,joined,event.labels)
                            append(physical_c,event,sector,T,m.circular(event,joined)[1],labels)
                        if field=="t" or (field=="b" and pair[-1]=="W-"):
                            joined = V.copy()
                            joined[1] += dt
                            append(complex_top,event,sector,T,m.circular(event,joined)[1],labels)
                    errors.append(checks)
                    print(event.name,event.field,E,sector,*checks,flush=True)
                    if max(checks)>1.e-8:
                        raise ArithmeticError("Independent control failed")
    cp = cp_check(circular)
    size = [len(s) for s in (rows,circular,physical,physical_c,complex_top,ward)]
    print("rows",size,"CP residual",cp,"worst checks",np.max(errors,axis=0))
    if size!=[4941,4941,540,540,648,36] or not np.isfinite(errors).all() or cp>1.e-9:
        raise ArithmeticError("Failed coverage or CP")
    for table,data,labels in (("reference",rows,"p1 p2"),("circular",circular,"h1 h2"),
                              ("physical-top",physical,"p1 p2"),("physical-top-circular",physical_c,"h1 h2"),
                              ("complex-top",complex_top,"h1 h2")):
        m.save(data,output/(table+".csv"),labels)
    with (output/"ward.csv").open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow("process field energy cosine mu real_prescription complex_prescription real_interference_change".split())
        writer.writerows(ward)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
