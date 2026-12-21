#!/usr/bin/env python3
"""Massive and massless independent four-gluon Feynman reference."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import permutations,product,combinations
from math import sqrt,pi,log
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"charged-boson-reference"))
import pairs as weak

nb,b,C,mz = weak.nb,weak.b,weak.C,weak.mz
g,TR,CA = b.gs,.5,3.
beta_g = 11*CA/3
beta = beta_g-4*TR*len(b.quarks)/3
scale = g*g*C
metric,one = b.metric,np.eye(4)
probe = ["1122","1212","1221","1144","1414","1441"]
pairs = ((0,1,2,3),(0,2,1,3),(0,3,1,2))


def generators():
    T = np.zeros((8,3,3),complex)
    for l,j,k in ((0,0,1),(3,0,2),(5,1,2)):
        T[l,j,k] = T[l,k,j] = .5
        T[l+1,j,k] = -.5j
        T[l+1,k,j] = .5j
    T[2] = np.diag([1.,-1.,0.])/2
    T[7] = np.diag([1.,1.,-2.])/(2*sqrt(3))
    trace = np.einsum("aij,bjk,cki->abc",T,T,T)
    F = 4*trace.imag
    return T,-1j*F,F


T,adj,f = generators()
colors = np.array([tuple(int(i)-1 for i in key) for key in probe])
basis_colors = tuple(colors.T)


def tensors(A):
    raw = np.einsum("aij,bjk,ckl,dli->abcd",A,A,A,A,optimize=True)
    return raw


def basis():
    A = tensors(T)
    X = [(A+A.conj()).transpose([order.index(i) for i in range(4)])
         for order in ((0,1,2,3),(0,2,1,3),(0,1,3,2))]
    D = np.einsum("ab,cd->abcd",np.eye(8),np.eye(8))/4
    Y = [D.transpose([order.index(i) for i in range(4)]) for order in pairs]
    np.testing.assert_allclose(sum(X),sum(Y),atol=1.e-15)
    A = np.stack((*X,*Y),axis=-1).real
    return A,A[basis_colors]


class Integrals:
    def __init__(self,folder):
        path = folder/"moments.so"
        b.integral_library(path)
        self.lib = ct.CDLL(str(path.resolve()))
        real = np.ctypeslib.ndpointer(float,flags="C_CONTIGUOUS")
        self.lib.coefficients.argtypes = [ct.c_int,real,real,real,np.ctypeslib.ndpointer(complex,
            shape=(4,5,5,5,5),flags="C_CONTIGUOUS")]
        self.lib.coefficients.restype = ct.c_int

    @lru_cache(512)
    def moments(self,offsets,ext,masses,rotate=False):
        n = len(offsets)
        j = n-1 if rotate else 0
        K = np.array(offsets,float)
        Q = np.roll(K,-j,axis=0)-K[j]
        sq,inv = np.roll(np.square(masses),-j),np.roll(np.array(ext,float),-j)
        if n==4:
            a,x,y = Q[1:]
            inv = np.r_[inv,b.dot(x,x),b.dot(y-a,y-a)]
        if n==2:
            inv = inv[:1]
        I = np.zeros((4,5,5,5,5),complex)
        code = self.lib.coefficients(n,Q[1:],inv,sq,I)
        if code or not np.isfinite(I).all():
            raise ArithmeticError(("Tensor failure",code,sq,inv))
        return K-K[j],I[(slice(None),)*(n+1)+(0,)*(4-n)]

    def __call__(self,legs,groups,masses,rotate):
        p,inv = zip(*(nb.group_legs(legs,gp) for gp in groups))
        if len(legs)==3 and len(groups)==2:
            # Exact complementary null invariant for the massless bubble.
            s = legs[next(i for i in range(3) if i not in next(x for x in groups if len(x)==2))].inv
            inv = (s,s)
        K = np.roll(np.cumsum(p,axis=0),1,axis=0)
        K[0] = 0.
        return self.moments(tuple(map(tuple,K)),inv,tuple(masses),rotate)

def product_trace(arrays,I):
    if len(arrays)<4:
        return weak.trace(arrays,I)
    A,B,U,V = arrays
    X = np.einsum("bjrc,aics->abrsij",B,A)
    Y = np.einsum("dlsb,ckbr->cdrskl",V,U)
    size = A.shape[-1]*B.shape[-2]*25
    return ((X.reshape(-1,25)@I.reshape(4,25,25)).reshape(4,-1,size)
            @Y.reshape(-1,size).T).reshape((4,*map(len,arrays)))


def orbital(legs,group,k,commutator=False):
    """Background gluon on an internal vector and its ghost, with color factored out."""
    a = legs[group[0]]
    if len(group)==1:
        D = b.dot(a.pol,np.vstack([2*k+a.p,2*one]))
        spin = 2*(a.p[:,None]*(a.pol*metric)[:,None,:]-a.pol[:,:,None]*(a.p*metric))
    else:
        c = legs[group[1]]
        D = np.zeros((len(a.pol)*len(c.pol),5))
        spin = np.zeros((len(D),4,4))
        if commutator:
            X = np.einsum("ai,bj->abij",a.pol,c.pol).reshape(-1,4,4)
            spin = -2*(X-X.swapaxes(-2,-1))*metric
        else:
            D[:,0] = -b.dot(a.pol,c.pol).ravel()
    A = D[:,:,None,None]*one
    A[:,0] += spin
    return A,D[:,:,None,None]


def color(group,H,representatives,commutator=False):
    first = H[representatives[:,group[0]]]
    if len(group)==1:
        return first
    other = H[representatives[:,group[1]]]
    return first@other+(-1 if commutator else 1)*(other@first)


def closed_product(links):
    A = links[0]
    for B in links[1:]:
        A = B@A
    return A.trace(axis1=1,axis2=2)


def transpose(terms,groups):
    order = [j for gp in groups for j in gp]
    return terms.transpose([0,*[1+order.index(j) for j in range(len(order))]])


def dress(value,t):
    return value[:,None]*t.reshape(1,-1,*([1]*(value.ndim-1)))


def gauge(moments,legs,groups,reps,rotate):
    K,I = moments(legs,groups,(0.,)*len(groups),rotate)
    shape = tuple(len(legs[j].pol) for group in groups for j in group)
    total = 0.
    for choices in product(*[range(len(gp)) for gp in groups]):
        matrices = [color(gp,adj,reps,j) for gp,j in zip(groups,choices)]
        weight = closed_product(matrices)
        if not weight.any():
            continue
        U,G = zip(*(orbital(legs,gp,k,j) for gp,k,j in zip(groups,K,choices)))
        val = product_trace(U,I)
        ghost = product_trace(G,I)
        val -= 2*ghost
        # D-4 = -2 eps, with separate UV, IR and double IR coefficients.
        val[1] -= 2*(ghost[0]+ghost[2])
        val[2] -= 2*ghost[3]
        total += dress(transpose(val.reshape(4,*shape),groups),weight)
    return .5*total


def quark_trace(moments,legs,order,rotate,masses):
    """Numerators stripped of representation, color and coupling factors."""
    groups = tuple((j,) for j in order)
    K,I = moments(legs,groups,masses,rotate)
    K = np.roll(K,-1,axis=0)
    pol = [legs[j].pol for j in order]
    n = len(pol)
    if n==4:
        angular = b.local(["G"]*4,pol)
    links = [{(i,j):b.link(V,False,k,M,i,j) for i,j in product(range(2),repeat=2)}
             for V,k,M in zip(pol,K,(*masses[1:],masses[0]))]
    total = 0.
    for states in product(range(2),repeat=n):
        path = list(zip(states,states[1:]+states[:1]))
        factors = [L[k] for L,k in zip(links,path)]
        term = product_trace(factors,I)
        if all(i==j for i,j in path):
            if n==4:
                term[1] += angular
            elif n==3:
                term[1] -= term[0]
            else:
                angular = np.zeros_like(I)
                angular[0,1:,1:] = np.diag(metric)*(sum(m*m for m in masses)-legs[0].inv/3)/4
                term[1] -= product_trace(factors,angular)[0]
        total += term
    return transpose(total,groups)


def proper(moments,legs,rotate):
    n = len(legs)
    reps = colors if n==4 else np.array([[0,1,2] if n==3 else [0,0]])
    groups = nb.partitions(legs,False) if n>2 else [((0,),(1,))]
    result = sum(gauge(moments,legs,G,reps,rotate) for G in groups)
    for order in nb.cyclic(legs,False):
        t = closed_product([T[reps[:,j]] for j in order])
        if t.any():
            trace = sum(quark_trace(moments,legs,order,rotate,(mass,)*n) for mass in b.quarks.values())
            result -= dress(trace,t)
    return C*g**n*result


def three(a,c,r):
    A = b.dot(a.pol,c.pol)[:,:,None]*b.dot(r.pol,a.p-c.p)
    A += b.dot(c.pol,r.pol)[None]*b.dot(a.pol,c.p-r.p)[:,None,None]
    A += b.dot(r.pol,a.pol).T[:,None,:]*b.dot(c.pol,r.p-a.p)[None,:,None]
    return 1j*g*A


def color_factor(order):
    X = np.einsum("abn,cdn->abcd",f,f)
    return X.transpose([order.index(j) for j in range(4)])


def propagator(moments,s,rotate):
    k = one[0 if s>0 else 3]*sqrt(abs(s))
    legs = [nb.Leg("G",sign*k,s,one[1:2]) for sign in (1,-1)]
    return proper(moments,legs,rotate)[:,0,0,0]


def external_shift():
    logs = sum(log(mz*mz/(m*m)) for m in b.quarks.values())
    return scale*np.array([beta,-8*TR*logs/3,-2*beta_g,0.])


def scatter(moments,event,rotate):
    B = np.zeros((len(probe),*event.shape),complex)
    V = proper(moments,event.legs,rotate)
    for order in pairs:
        a,c,u,d = [event.legs[j] for j in order]
        q = a.p+c.p
        s = b.dot(q,q)
        r = nb.Leg("G",-q,s,one)
        y = nb.Leg("G",q,s,one)
        X,Y = three(a,c,r),three(u,d,y)
        U = proper(moments,(a,c,r),rotate)[:,0]
        W = proper(moments,(u,d,y),rotate)[:,0]
        P = np.diag(metric)/s
        tree = weak.join(X,P,Y)
        term = weak.join(U,P,Y)+weak.join(X,P,W)
        term -= weak.m.times(propagator(moments,s,rotate)/s,tree)
        tree -= g*g*(np.einsum("ik,jl->ijkl",b.dot(a.pol,u.pol),b.dot(c.pol,d.pol))
                     -np.einsum("il,jk->ijkl",b.dot(a.pol,d.pol),b.dot(c.pol,u.pol)))
        back = [order.index(i) for i in range(4)]
        weight = color_factor(order)[basis_colors]
        B += weak.m.times(weight,tree.transpose(back))
        V += dress(term.transpose([0,*[k+1 for k in back]]),weight)
    V += weak.m.times(external_shift(),B)
    return B,V

def convert(raw):
    return raw[1]+pi**2*raw[3]/6


def color_insertion(B,i,j):
    swapped = np.moveaxis(B,(i,j),(0,1))
    dot = np.einsum("ami,anj->mnij",adj,adj)
    updated = np.tensordot(dot,swapped,axes=2)
    return np.moveaxis(updated,(0,1),(i,j))


def coefficients(event,values):
    return np.array([b.helicity(event,v)[1] for v in values])


def restore(projection,table):
    return (projection.reshape(-1,6)@table.reshape(6,-1)).reshape(8,8,8,8,*table.shape[1:])


def soft(event,B):
    V = -2*beta_g*B
    for i,j in combinations(range(4),2):
        s = 2*b.dot(event.legs[i].p,event.legs[j].p)
        V += 2*(log(mz**2/abs(s))+1j*pi*(s>0))*color_insertion(B,i,j)
    return V*scale


def normalization(moments):
    k = np.array([np.zeros(4),mz/2*(one[0]+one[3]),mz*one[3]])
    _,I = moments.moments(tuple(map(tuple,k)),(0.,0.,-mz**2),(0.,)*3)
    np.testing.assert_allclose(-mz*mz*I[:,0,0,0],[0.,-pi**2/6,0.,1.],atol=1.e-15)
    _,I = moments.moments(tuple(map(tuple,k[:2])),(0.,0.),(0.,0.))
    np.testing.assert_allclose(I[:,0,0],[1.,0.,-1.,0.],atol=1.e-15)


def emit(rows,event,labels,B,V):
    for index,key in enumerate(probe):
        for j in np.ndindex(B[index].shape):
            spins = [a[i] for i,a in zip(j,labels)]
            if "q" in spins:
                continue
            z = (index,*j)
            values = [B[z],V[3][z],V[2][z],convert(V)[z],V[1][z]]
            rows.append([event.E,event.z,mz,key,*spins,*[a for x in values for a in (x.real,x.imag)]])


def generate(folder,output):
    moments = Integrals(folder)
    normalization(moments)
    full,reduced = basis()
    if np.linalg.matrix_rank(reduced)!=5:
        raise ArithmeticError("Color probes do not span the representation")
    projection = full@np.linalg.pinv(reduced)
    # The probe projection has to reproduce all the full tensors separately.
    for X in (*[color_factor(o) for o in pairs],*np.moveaxis(full,-1,0)):
        np.testing.assert_allclose(restore(projection,X[basis_colors]),X,atol=1.e-14)
    rows,circular,averages,errors = [],[],[],[]
    for E,x in b.grid:
        event = nb.Event("AAAA",E,x)
        B,V = scatter(moments,event,False)
        other = scatter(moments,event,True)[1]
        tree = restore(projection,coefficients(event,B))
        extended = np.array([restore(projection,coefficients(event,A)) for A in V])
        UV,raw,IR,IR2 = extended
        ward = max([abs(np.take(M,2,axis=j+1)).max() for M,j in product((B,*V),range(4))])
        color = max(abs(Y-restore(projection,Y)[basis_colors]).max() for Y in (B,*V))
        errors.append([abs(UV).max(),abs(IR2+4*CA*scale*tree).max(),abs(IR-soft(event,tree)).max(),
                       ward,color,abs(other-V).max()])
        print(E,"UV, IR2, IR, Ward, color and routing",*errors[-1])
        labels = b.helicity(event,B[0])[0]
        emit(rows,event,event.labels,B,V)
        emit(circular,event,labels,coefficients(event,B),np.array([coefficients(event,Y) for Y in V]))
        norm = 4*64
        Born = np.vdot(tree,tree).real/norm
        inter = [2*np.vdot(tree,X)/norm for X in (IR2,IR,convert(extended),raw)]
        averages.append([E,x,mz,Born,*[y for v in inter for y in (v.real,v.imag)]])
        print("Averaged",averages[-1])
    if len(rows)!=288 or len(circular)!=288 or not np.isfinite(errors).all() or np.max(errors)>1.e-10:
        raise ArithmeticError("Failed independent controls")
    for file,head,data in (("reference","color p1 p2 p3 p4 born_re born_im",rows),
                           ("circular","color h1 h2 h3 h4 born_re born_im",circular),
                           ("averaged","born",averages)):
        with (output/(file+".csv")).open("w") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(("energy cosine mu "+head+" ir2_re ir2_im ir_re ir_im re im raw_re raw_im").split())
            writer.writerows(data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
