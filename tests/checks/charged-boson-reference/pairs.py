#!/usr/bin/env python3
"""Independent bosonic backgrounds and two-spinor Feynman amplitudes for W pairs."""
import argparse
from functools import lru_cache
from itertools import permutations,product
from math import sqrt,pi,log,acosh
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"neutral-elastic-reference"))
import elastic as ne

m,nb,b,weak = ne.m,ne.nb,ne.b,ne.weak
e,sw,cw = m.e,m.sw,m.cw
mw,mz,mh,z,h,v,C = m.mw,m.mz,m.mh,m.z,m.h,m.v,m.C
g,w = e/sw,mw**2
one,metric = np.eye(4),b.metric
Leg = nb.Leg
codes = ("W+","W-","Z","A","h")
index = {a:i for i,a in enumerate(codes)}
charge = np.array([1,-1,0,0,0])
conjugate = {"W+":"W-","W-":"W+","A":"A","Z":"Z","h":"h"}
channels = (("A","A"),("A","Z"),("A","h"),("Z","Z"),("Z","h"),("h","h"),("W+","W-"))


class Event:
    def __init__(self,pair,E,x):
        temp = nb.Event("".join("Z" if a.startswith("W") else a for a in pair)+"ZZ",E,x)
        self.name = "".join(pair)+"W+W-"
        self.labels,self.shape = temp.labels,temp.shape
        self.z,self.E = x,E
        self.legs = []
        for i,f in enumerate((*pair,"W-","W+")):
            if not f.startswith("W"):
                self.legs.append(temp.legs[i])
                continue
            r = np.array([sqrt(1-x*x),0.,x]) if i>=2 else np.array([0.,0.,1.])
            n = (-1)**(i%2)*r
            k = sqrt(E*E/4-w)
            P = (-1)**(i//2)*np.array([E/2,*(k*n)])
            pol = temp.legs[i].pol.copy()
            pol[-1] = np.array([k,*(E*n/2)])/mw
            self.legs.append(Leg(f,P,w,pol))


def rotations():
    """Adjoint and real Higgs representation with physical charge eigenstates."""
    rotation = np.array([[1,1,0,0],[1j,-1j,0,0],[0,0,cw,sw],[0,0,-sw,cw]],complex)
    rotation[:,:2] /= sqrt(2)
    phi = np.eye(4,dtype=complex)
    phi[:2,:2] = -np.array([[1,1],[-1j,1j]])/sqrt(2)
    adj = np.zeros((4,4,4),complex)
    adj[:3,:3,:3] = np.moveaxis(1j*g*np.cross(np.eye(3)[:,None,:],np.eye(3)),1,-1)
    generators = np.zeros((4,4,4),complex)
    basis = np.array([[1,0],[1j,0],[0,1j],[0,1]],complex)
    for a,H in enumerate([*(g*b.sigma[1:]/2),e/cw*np.eye(2)/2]):
        generators[a] = (basis.conj()@(1j*H)@basis.T).real
    G = np.einsum("ai,abc->ibc",rotation,adj)
    R = np.einsum("ai,abc->ibc",rotation,generators)
    T = rotation.conj().T@G@rotation
    S = -1j*phi.conj().T@R@phi
    assert abs(T[3,0,0]-e)<1.e-14 and abs(S[3,0,0]-e)<1.e-14
    return rotation,phi,T,S,R


rotation,phi,T,S,R = rotations()
# A field stores its vector components and its scalar (when present),
# followed by its ghost. The Higgs is a separate scalar state.
slots = (slice(0,6),slice(6,12),slice(12,18),slice(18,23),slice(23,24))
vec = np.array([0,6,12,18])[:,None]+np.arange(4)
sca = np.array([4,10,16,23])
ghost = np.array([5,11,17,22])
M = (mw,mw,mz,0.,mh)
dPhi = np.array([0.,0.,0.,1.])
background = v*dPhi


def quantum(legs,group,shift):
    """Quadratic operator in a physical external background. No loop amplitudes as input."""
    A = legs[group[0]]
    i = index[A.field]
    N = len(group)
    count = np.prod([len(legs[i].pol) for i in group])
    B = np.zeros((count,5,24,24),complex)
    def diagonal(P,Q):
        B[:,:,ghost[:,None],ghost] = P
        B[:,:,sca[:,None],sca] = Q
        for k in range(4):
            B[:,:,vec[:,k,None],vec[:,k]] = P
    def spin(P,J):
        B[:,0,vec[:,:,None,None],vec] += P[None,:,None,:,None]*J[:,None,:,None,:]
    def cross(D):
        # Vector to scalar mixing, with one differentiated background.
        P = 2*np.einsum("abc,...kb->...akc",R,D)
        B[:,0,vec[:,:,None],sca] = np.einsum("...akc,cd->...akd",P[:,[1,0,2,3]],phi)
        B[:,0,sca[:,None,None],vec] = -np.einsum("dc,...akc->...dak",phi.conj().T,P)*metric

    if all(legs[j].field=="h" for j in group):
        K = np.diag([2*w,2*w,2*z,0.])/v**N
        H = np.diag([2*w+h,2*w+h,2*z+h,3*h])/v**N
        diagonal(np.einsum("i,jk->ijk",np.eye(5)[0],K),np.einsum("i,jk->ijk",np.eye(5)[0],H))
        if N==1:
            cross(-1j*A.p[None,:,None]*dPhi)
    elif N==1:
        D = b.dot(A.pol,np.vstack([2*shift+A.p,2*one]))
        diagonal(D[:,:,None,None]*T[i],D[:,:,None,None]*S[i])
        spin(2*T[i],A.p[:,None]*(A.pol*metric)[:,None,:]-A.pol[:,:,None]*(A.p*metric))
        cross(A.pol[:,:,None]*(R[i]@background))
    elif any(legs[j].field=="h" for j in group):
        V = next(legs[j] for j in group if legs[j].field!="h")
        cross(V.pol[:,:,None]*(R[index[V.field]]@dPhi))
    else:
        H = legs[group[1]]
        j = index[H.field]
        D = -b.dot(A.pol,H.pol).reshape(-1,1,1,1)*np.eye(5)[0,:,None,None]
        diagonal(D*(T[i]@T[j]+T[j]@T[i]),D*(S[i]@S[j]+S[j]@S[i]))
        U = np.einsum("ai,bj->abij",A.pol,H.pol).reshape(-1,4,4)
        spin(-2*(T[i]@T[j]-T[j]@T[i]),(U-U.swapaxes(-2,-1))*metric)
    B[abs(B)<2.e-14] = 0.
    return B

def shell_bubble(q,s,mass):
    """External W derivative with a massless photon, Taylor expanded at s=w."""
    a,d = [x*x for x in mass]
    if sorted((a,d))!=[0.,w]:
        raise ValueError(mass)
    L = 2+log(z/w)
    B = np.array([1.,L,0.])-(s-w)/(2*w)*np.array([0.,L,1.])
    A = np.array([1.,L-1,0.])
    u = d-a-s
    P = ((a-d)*A+u*B)/(2*s)
    Q = (d*A+u*P)/2
    T = (d*A+a*B-Q)/3
    T[1] += 2*T[0]/3
    result = np.zeros((3,5,5),complex)
    result[:,0,0] = B
    result[:,1:,0] = result[:,0,1:] = P[:,None]*q
    result[:,1:,1:] = m.times(T,np.diag(metric))+m.times((Q-T)/s,np.outer(q,q))
    return result


class Integrals(ne.Integrals):
    @lru_cache(1280)
    def coefficients(self,offsets,inv,mass,rotate,taylor):
        n = len(mass)
        if n==1:
            r = mass[0]**2
            return np.array([r,r*(1+log(z/r)) if r else 0.,0.],complex)[:,None]
        if taylor and n==2 and 0. in mass:
            return shell_bubble(np.array(offsets[1]),inv[0],mass)
        _,table = self.opened(offsets,inv,mass,rotate)
        ir = np.zeros_like(table[0])
        if n>=3 and 0. in mass and mw in mass:
            self.select(1.)
            try:
                if n==3:
                    _,other = m.nu.Integrals.opened.__wrapped__(self,offsets,inv,mass,rotate)
                else:
                    j = n-1 if rotate else 0
                    K = np.array(offsets)
                    a,x,y = (np.roll(K,-j,axis=0)-K[j])[1:]
                    sq = (*np.roll(inv,-j),b.dot(x,x),b.dot(y-a,y-a))
                    other = self.box.__wrapped__(tuple(map(tuple,(a,x,y))),sq,tuple(np.roll(mass,-j)))
                ir = other[1]-table[1]
            finally:
                self.select(0.)
        result = np.concatenate((table,ir[None]))
        return result[:,:,:,0] if n==2 else result


def tensor(moments,legs,groups,rotate,taylor):
    p,inv = zip(*(nb.group_legs(legs,gp) for gp in groups))
    if len(legs)==3 and len(groups)==2:
        inv = tuple(legs[gp[0]].inv if len(gp)==1 else legs[next(i for i in range(3) if i not in gp)].inv for gp in groups)
    K = np.roll(np.cumsum(p,axis=0),1,axis=0)
    K[0] = 0.
    def coeff(mass):
        return moments.coefficients(tuple(map(tuple,K)),inv,mass,rotate,taylor)
    return K-K[-1 if rotate and len(groups)>1 else 0],coeff


def trace(arrays,I):
    if len(arrays)==1:
        return np.einsum("aii,j->ja",arrays[0][:,0],I[:,0])
    if len(arrays)==2:
        return np.einsum("aijs,blsj,zil->zab",*arrays,I,optimize=True)
    if len(arrays)==3:
        return nb.loop_trace(arrays,I)
    A,B,D,E = arrays
    left = np.einsum("bjrc,aics->abrsij",B,A)
    right = np.einsum("dlsb,ckbr->cdrskl",E,D)
    shape = [len(T) for T in arrays]
    edges = A.shape[-1]*B.shape[-2]
    first = left.reshape(-1,25)@I.reshape(3,25,25)
    first = first.reshape(3,shape[0]*shape[1],edges*25)
    return (first@right.reshape(-1,edges*25).T).reshape((3,*shape))


def vector_loop(moments,legs,groups,rotate,taylor=False):
    n = len(groups)
    K,coeff = tensor(moments,legs,groups,rotate,taylor)
    order = [i for gp in groups for i in gp]
    shape = [len(legs[i].pol) for i in order]
    total = np.zeros((3,*shape),complex)
    # Close the trace over species, retaining only nonzero blocks.
    blocks = []
    for gp,k in zip(groups,K):
        B = quantum(legs,gp,k)
        Q = sum(charge[index[legs[i].field]] for i in gp)
        choices = {}
        for i,j in product(range(5),repeat=2):
            if charge[j]!=charge[i]+Q:
                continue
            part = B[:,:,slots[j],slots[i]]
            if part.any():
                choices[i,j] = part
        if not choices:
            return total.transpose([0,*[order.index(i)+1 for i in range(len(order))]])
        blocks.append(choices)
    def routes(path):
        if len(path)==n:
            if (path[-1],path[0]) in blocks[-1]:
                yield tuple(path)
            return
        for i,j in blocks[len(path)-1]:
            if i==path[-1]:
                yield from routes([*path,j])
    for start in range(5):
        for path in routes([start]):
            arrays = [block[i,j] for block,i,j in zip(blocks,path,path[1:]+path[:1])]
            I = coeff(tuple(M[t] for t in path))
            if 4 in path:
                val = trace(arrays,I)
            else:
                ghost = [a[:,:,-1:,-1:] for a in arrays]
                val = trace([a[:,:,:-1,:-1] for a in arrays],I)
                if all(x.any() for x in ghost):
                    # Two ghosts have opposite statistics and the D-4
                    # spin surplus has just the same orbital couplings.
                    gc = trace(ghost,I)
                    val -= 2*gc
                    val[1] -= 2*gc[0]
            total += val.reshape(3,*shape)
    return .5*C*total.transpose([0,*[order.index(i)+1 for i in range(len(order))]])


def doublets(fields):
    if "W+" not in fields:
        for f in nb.masses:
            if f!="nu" or set(fields)=={"Z"}:
                yield [f]*len(fields)
        return
    for up,down in (("nu","e"),("nu","m"),("nu","l"),*b.doublets):
        first = down if fields.index("W+")<fields.index("W-") else up
        f = first
        path = []
        for field in fields:
            if field=="W+":
                if f!=down:
                    break
                f = up
            if field=="W-":
                if f!=up:
                    break
                f = down
            path.append(f)
        if len(path)==len(fields) and f==first:
            yield path


def matter_loop(moments,legs,order,rotate):
    fields = [legs[i].field for i in order]
    pol = [legs[i].pol for i in order]
    n = len(legs)
    K,coeff = tensor(moments,legs,tuple((i,) for i in order),rotate,False)
    value = np.zeros((3,*map(len,pol)),complex)
    if n==4:
        angular = b.local(fields,pol)
    for fs in doublets(fields):
        masses = tuple(nb.masses[f] for f in fs)
        couplings = [((m.gw,0.) if t.startswith("W") else nb.charges(t,f)) for t,f in zip(fields,fs)]
        if any(not any(q) for q in couplings):
            continue
        I = coeff((masses[-1],*masses[:-1]))
        links = [{(i,j):b.link(p,t=="h",K[(k+1)%n],M,i,j) for i,j in product(range(2),repeat=2)}
                 for k,(p,t,M) in enumerate(zip(pol,fields,masses))]
        Nc = (1 if "W+" in fields else 3) if fs[0]=="nu" else nb.color[fs[0]]
        for bits in product(range(2),repeat=n):
            weight = Nc*np.prod([q[i] for q,i in zip(couplings,bits)])
            if not weight:
                continue
            edges = list(zip(bits,bits[1:]+bits[:1]))
            A = [L[path] for L,path in zip(links,edges)]
            term = trace(A,I)
            if n==4 and all((i^(t=="h"))==j for (i,j),t in zip(edges,fields)):
                term[1] += angular
            elif n==3:
                factors = [j for j,(a,d) in enumerate(edges) if (a^(fields[j]=="h"))==d]
                if len(factors)==3:
                    # Three vector vertices give the 2-D contraction.
                    # Two scalar insertions and one vector have zero
                    # summed trace after both orientations.
                    term[1] -= term[0]
                elif len(factors)==2:
                    pivot = next(j for j in factors if (j-1)%3 in factors)
                    term[1] -= (.5 if fields[pivot]=="h" else 1.)*term[0]
            elif n==2:
                only = np.zeros_like(I)
                only[0,1:,1:] = np.diag(metric)*(sum(M*M for M in masses)-legs[0].inv/3)/4
                term[1] -= (.5 if fields[0]=="h" else 1.)*trace(A,only)[0]
            value += weight*term
    return -C*value.transpose([0,*[order.index(j)+1 for j in range(n)]])


def proper(moments,legs,rotate=False,taylor=False):
    n = len(legs)
    groups = nb.partitions(legs,False) if n>2 else (((0,),(1,)),((0,1),))
    V = sum(vector_loop(moments,legs,gp,rotate,taylor) for gp in groups)
    F = sum(matter_loop(moments,legs,order,rotate) for order in nb.cyclic(legs,False))
    return V+F

def tree_vertex(legs):
    names = [a.field for a in legs]
    shape = tuple(len(a.pol) for a in legs)
    vectors = [i for i,x in enumerate(names) if x!="h"]
    def pair(i,j):
        dims = [shape[k] if k in (i,j) else 1 for k in range(len(shape))]
        B = b.dot(legs[i].pol,legs[j].pol)
        return (B if i<j else B.T).reshape(dims)
    def dot(i,q):
        dims = [shape[k] if k==i else 1 for k in range(len(shape))]
        return b.dot(legs[i].pol,q).reshape(dims)
    zero = np.zeros(shape)
    if sum(charge[index[x]] for x in names):
        return zero
    if not vectors:
        return np.full(shape,-3*h/v**(len(names)-2))
    if len(vectors)==2:
        i,j = vectors
        if sorted((names[i],names[j])) in (["W+","W-"],["Z","Z"]):
            return pair(i,j)*2*b.mass[names[i]]**2/v**(len(names)-2)
        return zero
    if "h" in names or "W+" not in names:
        return zero
    if len(names)==3:
        i,j = names.index("W+"),names.index("W-")
        k = 3-i-j
        q = e if names[k]=="A" else e*cw/sw
        return q*sum(pair(a,d)*dot(c,legs[a].p-legs[d].p)
                     for a,d,c in ((i,j,k),(j,k,i),(k,i,j)))
    # Four-vector interaction from the nonabelian field strength.
    basis = [rotation[:3,index[x]] for x in names]
    result = zero.copy()
    for a,d,c,r in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        color = np.dot(np.cross(basis[a],basis[d]),np.cross(basis[c],basis[r])).real
        result -= g*g*color*(pair(a,c)*pair(d,r)-pair(a,r)*pair(d,c))
    return result


@lru_cache(256)
def propagator_corrections(moments,a,d,s,rotate,taylor=False):
    axis = 0 if s>0 else 3
    q = sqrt(abs(s))*one[axis]
    pol = one[:1] if a=="h" else one[[1,axis]]
    legs = (Leg(a,q,s,pol),Leg(d,-q,s,pol))
    result = proper(moments,legs,rotate,taylor)
    return result[:,0,0],(-metric[axis]*result[:,1,1] if a!="h" else None)


@lru_cache(None)
def wave(moments):
    t = m.constants(moments).copy()
    t["w"] = 2*w*(t["v"]+t["e"]-t["s"])
    value = propagator_corrections(moments,"W+","W-",w,False)[0]
    np.testing.assert_allclose(t["w"].real,value.real,rtol=1.e-12,atol=1.e-11)
    t["dc"] = (t["w"]/w-t["z"]/z)/2
    def derivative(step):
        weights = np.array([-1.,9.,-45.,45.,-9.,1.])/(60*step*w)
        vals = np.array([propagator_corrections(moments,"W+","W-",w*(1+j*step),False,True)[0].real
                         for j in (-3,-2,-1,1,2,3)])
        return -weights@vals
    t["WW"] = derivative(.001)
    np.testing.assert_allclose(t["WW"],derivative(.002),atol=5.e-12,rtol=5.e-10)
    t["AA"] = -2*t["e"]
    return t


def shifted_tree(legs,t):
    names = [a.field for a in legs]
    A = tree_vertex(legs)
    if not A.any():
        return A,np.zeros((3,*A.shape),complex)
    if "h" in names:
        N = names.count("h")
        shift = (t["cubic"]-(N-2)*t["v"] if N>=3 else
                 t["w"]/w-N*t["v"] if "W+" in names else t["z"]/z-N*t["v"])
    elif names.count("W+")==2:
        shift = 2*(t["e"]-t["s"])
    else:
        shift = names.count("A")*t["e"]+names.count("Z")*(t["e"]+t["dc"]-t["s"])
    return A,m.times(shift,A).astype(complex)


def channels_for(pair):
    charge_sum = sum(charge[index[f.field]] for f in pair)
    return [x for x in codes if charge[index[x]]==-charge_sum]


def join(A,K,B):
    return np.einsum("...abi,...ij,...cdj->...abcd",A,K,B)


def transition(q,s,source):
    if source=="h":
        return np.array([[-1/(s-h)]])
    sq = b.mass[source]**2
    return (np.diag(metric)-np.outer(q,q)/(sq or s))/(s-sq)


def dressed(moments,q,s,x,y,t,rotate):
    transverse,longitudinal = propagator_corrections(moments,conjugate[x],conjugate[y],s,rotate)
    if x=="h":
        return m.times(-(transverse-t["h"])/(s-h),transition(q,s,x))
    P = np.outer(q,q)/s
    Q = np.diag(metric)-P
    a,c = b.mass[x]**2,b.mass[y]**2
    if "A" in (x,y):
        return m.times(-transverse/((s-a)*(s-c)),Q)
    delta = t["z"] if x=="Z" else t["w"]
    return m.times(-(transverse-delta)/(s-a)**2,Q)+m.times(-(longitudinal-delta)/a**2,P)


def exchange(moments,legs,t,rotate,tree_only):
    a,c,d,f = legs
    q = a.p+c.p
    s = b.dot(q,q)
    shape = tuple(len(L.pol) for L in legs)
    B = np.zeros(shape)
    V = np.zeros((3,*shape),complex)
    if not channels_for((a,c)):
        return B,V
    def side(A,D,r,x):
        return (A,D,Leg(x,r,s,one[:1] if x=="h" else one))
    for x in channels_for((a,c)):
        left = side(a,c,-q,x)
        right = side(d,f,q,conjugate[x])
        X,U = shifted_tree(left,t)
        Y,R = shifted_tree(right,t)
        K = transition(q,s,x)
        B += join(X,K,Y)
        if tree_only:
            continue
        if Y.any():
            V += join(U+proper(moments,left,rotate),K,Y)
        if X.any():
            V += join(X,K,R+proper(moments,right,rotate))
        if X.any() and Y.any():
            V += join(X,dressed(moments,q,s,x,conjugate[x],t,rotate),Y)
    if not tree_only:
        for x,y in (("A","Z"),("Z","A")):
            X = tree_vertex(side(a,c,-q,x))
            Y = tree_vertex(side(d,f,q,y))
            if X.any() and Y.any():
                V += join(X,dressed(moments,q,s,x,y,t,rotate),Y)
    return B,V


def calculate(moments,legs,t,rotate=False,tree_only=False):
    B,V = shifted_tree(legs,t)
    if not tree_only:
        V += proper(moments,legs,rotate)
    for order in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        X,Y = exchange(moments,[legs[i] for i in order],t,rotate,tree_only)
        back = [order.index(i) for i in range(4)]
        B += X.transpose(back)
        V += Y.transpose([0,*[j+1 for j in back]])
    return B,V


def total(moments,event,rotate=False,tree_only=False):
    t = wave(moments)
    legs = event.legs
    B,V = calculate(moments,legs,t,rotate,tree_only)
    if not tree_only:
        for i,k in enumerate(legs):
            V += m.times(t[k.field[0].upper()*2]/2,B)
            if k.field=="Z":
                extra = list(legs)
                extra[i] = k._replace(field="A")
                other,_ = calculate(moments,extra,t,rotate,True)
                V += m.times(t["az"],other)
    return B,V

def absorptive(moments,event):
    """Imaginary W mass correction at fixed external momenta for the Ward control."""
    legs = event.legs
    imaginary = 1j*propagator_corrections(moments,"W+","W-",w,False)[0][1].imag
    result = np.zeros(event.shape,complex)
    for order in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        a,c,d,r = [legs[i] for i in order]
        q = a.p+c.p
        s = b.dot(q,q)
        for x in channels_for((a,c)):
            if not x.startswith("W"):
                continue
            X = tree_vertex((a,c,Leg(x,-q,s,one)))
            Y = tree_vertex((d,r,Leg(conjugate[x],q,s,one)))
            delta = imaginary*(transition(q,s,x)+np.outer(q,q)/w**2)/(s-w)
            result += join(X,delta,Y).transpose([order.index(i) for i in range(4)])
    return result


def infrared(event):
    charged = [L for L in event.legs if L.field.startswith("W")]
    value = -len(charged)/2
    for j,a in enumerate(charged):
        for c in charged[:j]:
            q = b.dot(a.p,c.p)/w
            R = (acosh(abs(q))-1j*pi*(q>0))/sqrt(1-1/q**2)
            value -= charge[index[a.field]]*charge[index[c.field]]*R
    return 2*C*e*e*value


def ward(event,T):
    return max([0.,*[abs(np.take(T,ax.index("q"),axis=i)).max()
                     for i,ax in enumerate(event.labels) if "q" in ax]])


def check_pole(moments):
    """Three-pole hWW evaluation at imaginary three-momentum."""
    E = mh/2
    k = sqrt(w-E*E)
    grid = np.array([-1.,-.6,-.2,.2,.6,1.])
    rows = []
    for y in grid:
        p,r = E*one[0]+y*k*one[1],E*one[0]-y*k*one[1]
        a,c = (y*k*one[0]+E*one[1])/mw,(y*k*one[0]-E*one[1])/mw
        legs = (Leg("W-",p,w,np.array([a,one[2]])),Leg("h",-p-r,h,one[:1]),
                Leg("W+",r,w,np.array([c,one[2]])))
        rows.append(proper(moments,legs)[:,[0,1],0,[0,1]])
    powers = np.arange(6)
    weights = np.linalg.solve(grid[None,:]**powers[:,None],1j**powers)
    vertex = np.einsum("a,ajk->jk",weights,rows)
    t = wave(moments)
    B = np.array([(h-2*w)/v,-2*w/v])
    V = vertex+m.times(t["w"]/w-t["v"]+t["WW"]+t["HH"]/2,B)
    with (here.parent/"closed-hvv-reference"/"reference.csv").open() as stream:
        values = {r["spin"]:np.array([0.,complex(float(r["re"]),float(r["im"])),float(r["ir"])])
                  for r in ne.csv.DictReader(stream) if r["vector"]=="W" and r["sector"]=="full" and float(r["mu"])<1.5*mz}
    test = np.max(abs(V-np.array([values["LL"],values["TT"]]).T))/np.linalg.norm(B)
    print("hWW signed closure",test)
    return test

def check_links():
    """Validate the representation matrices against the independent neutral implementation."""
    for field in ("A","Z","h"):
        leg = Leg(field,np.array([300.,10.,20.,30.]),0.,one[:1] if field=="h" else one)
        q = quantum([leg],(0,),np.zeros(4))
        old = nb.charged_link([leg],(0,),np.zeros(4))
        np.testing.assert_allclose(q[:,:,:6,:6],old,atol=3.e-13)
        if field!="A":
            u = np.array([12,13,14,15,16,23,17])
            np.testing.assert_allclose(q[:,:,u,:][:,:,:,u],weak.neutral_link([leg],(0,),np.zeros(4)),atol=3.e-13)


def generate(folder,output):
    check_links()
    moments = Integrals(folder)
    if check_pole(moments)>2.e-11:
        raise ArithmeticError("hWW signed check failed")
    rows,circular,averages,errors,wards = [],[],[],[],[]
    for pair,(E,x) in product(channels,b.grid):
        event = Event(pair,E,x)
        B,V = total(moments,event)
        _,T = total(moments,event,True)
        labels,tree = b.helicity(event,B)
        norm = np.linalg.norm(tree)
        uv,soft,reroute = abs(V[0]).max(),abs(V[2]-B*infrared(event)).max(),abs(V-T).max()
        before,after,change = 0.,0.,0.
        if "A" in pair:
            D = absorptive(moments,event)
            before,after = ward(event,V[1])/norm,ward(event,V[1]+D)/norm
            change = abs((tree.conj()*b.helicity(event,D)[1]).real).max()/norm**2
            wards.append([event.name,E,x,mz,before,after,change])
        errors.append([uv/norm,soft/norm,reroute/norm,ward(event,B)/norm,after,change])
        print(event.name,E,"UV, soft, routing, Ward and dispersive shift",*errors[-1],flush=True)
        ne.basis(event,B,V,rows,circular,averages)
    print("Rows",len(rows),"maximum errors",np.max(errors,axis=0))
    if len(rows)!=918 or len(circular)!=918 or not np.isfinite(errors).all() or np.max(errors)>1.e-9:
        raise ArithmeticError("Failed checks")
    ne.tables(output,rows,circular,averages)
    with (output/"ward.csv").open("w") as stream:
        writer = ne.csv.writer(stream,lineterminator="\n")
        writer.writerow("process energy cosine mu real_prescription complex_prescription real_interference_change".split())
        writer.writerows(wards)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
