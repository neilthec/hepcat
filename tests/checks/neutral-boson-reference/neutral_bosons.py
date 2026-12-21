#!/usr/bin/env python3
"""Independent two-spinor Feynman reference for loop-induced neutral scattering."""
import argparse
import csv
from cmath import log,sqrt
from functools import lru_cache
from itertools import combinations,permutations,product
from math import pi
from pathlib import Path
from typing import NamedTuple
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"gluon-current-reference"))
import gluon_current as gc

b = gc.b
e,sw,cw,mw,mz,mh,v = b.e,b.sw,b.cw,b.mw,b.mz,b.mh,b.vev
fields = ("AAAA","AAAZ","AAAh","AAZZ","AAZh","AAhh","AZZZ","AZZh","AZhh","Ahhh","ZZZh","Zhhh")
masses = {**b.quarks,**{f:b.model["M"+f] for f in "eml"},"nu":0.}
color = {f:(3 if f in b.quarks or f=="nu" else 1) for f in masses}


class Leg(NamedTuple):
    field: str
    p: np.ndarray
    inv: float
    pol: np.ndarray


class Event:
    """The first incident and first outgoing particles define the angle."""
    def __init__(self,name,E,z):
        self.name,self.E,self.z = name,E,z
        u,y = np.eye(4)[1:3]
        x = np.sqrt(1-z*z)
        t = np.array([0.,z,0.,-x])
        self.legs,self.labels = [],[]
        for i,(a,c) in enumerate((name[:2],name[2:])):
            sign = (-1)**i
            energy = (E*E+b.mass[a]**2-b.mass[c]**2)/(2*E)
            k = np.sqrt(energy**2-b.mass[a]**2)
            n = np.array([x,0.,z]) if i else np.array([0.,0.,1.])
            for h,r,w in ((a,n,energy),(c,-n,E-energy)):
                p = sign*np.array([w,*(k*r)])
                if h=="h":
                    axes = {"h":np.array([1.,0.,0.,0.])}
                else:
                    axes = {"t":t,"y":y} if i else {"x":u,"y":y}
                    if h=="Z":
                        axes["L"] = np.array([k,*(w*r)])/mz
                    else:
                        axes["q"] = p/w
                self.labels.append(tuple(axes))
                self.legs.append(Leg(h,p,b.mass[h]**2,np.array(list(axes.values()))))
        self.shape = tuple(map(len,self.labels))


def group_legs(legs,group):
    if len(group)==1:
        h = legs[group[0]]
        return h.p,h.inv
    p = sum(legs[i].p for i in group)
    return p,b.dot(p,p)


def bubble(s,m):
    """Equal masses. The odd moment follows by reversing the routing."""
    if s==0:
        value = log(mz**2/m**2)
    else:
        beta = sqrt(1-4*m*m/s)
        value = log(mz**2/m**2)+2+beta*log((beta-1)/(beta+1))
    return np.array([1.,value])


class Moments:
    def __init__(self,folder):
        self.box = b.integral_library(folder/"box.so")
        self.tri = gc.triangles(folder/"triangle.so")

    @lru_cache(4096)
    def cached(self,p,inv,m):
        n = len(p)
        shifts = np.cumsum(p,axis=0)
        shifts[-1] = 0.
        if n==4:
            q = tuple(tuple(row) for row in shifts[:3])
            A,B = shifts[1],np.array(p[1])+p[2]
            result = self.box(q,(*inv,b.dot(A,A),b.dot(B,B)),(m,)*4)
        elif n==3:
            result = self.tri(shifts[:2],inv,m)
        else:
            result = np.zeros((2,5,5),complex)
            result[:,0,0] = bubble(inv[0],m)
            result[:,0,1:] = result[:,1:,0] = -.5*result[:,0,0,None]*shifts[0]
        return shifts,result

    def __call__(self,legs,groups,m):
        p,inv = zip(*(group_legs(legs,group) for group in groups))
        return self.cached(tuple(map(tuple,p)),inv,m)


def loop_trace(links,moments):
    """Cyclic product of affine insertion matrices with Cartesian moments."""
    n = len(links)
    if n==2:
        return np.einsum("aijs,blsj,zil->zab",*links,moments,optimize=True)
    A,B = links[:2]
    left = np.einsum("bjrc,aics->abrsij",B,A)
    if n==3:
        return np.einsum("abrsij,zijk,cksr->zabc",left,moments,links[2],optimize=True)
    C,D = links[2:]
    right = np.einsum("dlsb,ckbr->cdrskl",D,C)
    nspin = A.shape[-1]**2
    first = left.reshape(-1,25)@moments.reshape(2,25,25)
    shape = [len(f) for f in links]
    first = first.reshape(2,shape[0]*shape[1],nspin*25)
    return (first@right.reshape(-1,nspin*25).T).reshape((2,*shape))


def cyclic(legs,rotate):
    for tail in permutations(range(1,len(legs))):
        order = (0,*tail)
        yield order[1:]+order[:1] if rotate else order


def charges(h,f):
    t = .5 if f in ("u","c","t","nu") else -.5
    q = t+(1/6 if f in b.quarks else -.5)
    if h=="h":
        return (masses[f]/v,)*2
    if h=="A":
        return (e*q,)*2
    return (e*(t-q*sw**2)/(sw*cw),-e*q*sw/cw)


def fermion_trace(moments,legs,order):
    """Closed fermion arrow with all masses and both chiral couplings."""
    group = tuple((j,) for j in order)
    fields = [legs[j].field for j in order]
    pol = [legs[j].pol for j in order]
    N = len(legs)
    result = np.zeros((2,*map(len,pol)),complex)
    if N==4:
        angular = b.local(fields,pol)
    for f,m in masses.items():
        if f=="nu" and set(fields)!={"Z"}:
            continue
        shifts,I = moments(legs,group,m)
        c = [charges(name,f) for name in fields]
        links = [{(a,d):b.link(P,x=='h',shifts[j],m,a,d) for a,d in product(range(2),repeat=2)}
                 for j,(x,P) in enumerate(zip(fields,pol))]
        value = np.zeros_like(result)
        for spin in product(range(2),repeat=N):
            coeff = np.prod([c[j][a] for j,a in enumerate(spin)])
            if coeff==0:
                continue
            path = list(zip(spin,spin[1:]+spin[:1]))
            term = loop_trace([L[k] for L,k in zip(links,path)],I)
            if N==4 and all((a^(x=='h'))==d for (a,d),x in zip(path,fields)):
                term[1] += angular
            value += coeff*term
        if N==3 and fields.count("h")==1:
            i,j = (k for k,h in enumerate(fields) if h!="h")
            # The scalar loop-end sources are applied after this trace.
            u = b.dot(pol[i],pol[j])
            value[1] += (m*m/v)*sum(c[i])*sum(c[j])/2*np.expand_dims(u,fields.index("h"))
        result += color[f]*value
    return -result.transpose([0,*[order.index(i)+1 for i in range(N)]])/(16*pi*pi)


def partitions(legs,rotate):
    """Cyclic orders with unordered adjacent seagull legs."""
    n = len(legs)
    for order in cyclic(legs,rotate):
        yield tuple((i,) for i in order)
    for pair in combinations(range(n),2):
        rest = [i for i in range(n) if i not in pair]
        for tail in permutations(rest):
            order = (pair,*[(i,) for i in tail])
            yield order[1:]+order[:1] if rotate else order
        if n==4 and pair[0]==0:
            yield (tuple(rest),pair) if rotate else (pair,tuple(rest))


def Q(h):
    if h=="A":
        return np.array([e,e,e])
    return e*np.array([cw/sw,(cw**2-sw**2)/(2*sw*cw),cw/sw])


def charged_link(legs,group,shift):
    """W, charged scalar and ghost on a common charged line in background Feynman gauge."""
    a = legs[group[0]]
    w,scalar = 4,4
    shape = [len(legs[i].pol) for i in group]
    T = np.zeros((int(np.prod(shape)),5,6,6))
    def diagonal(values):
        part = T[:,:values.shape[1]]
        part[:,:,:w,:w] = values[:,:,None,None,0]*np.eye(w)
        part[:,:,scalar,scalar] = values[:,:,1]
        part[:,:,5,5] = values[:,:,2]
    mass = np.array([2*mw*mw,2*mw*mw+mh*mh,2*mw*mw])
    def mixing(vec):
        T[:,0,:w,scalar] = 2*mw*mz/v*vec
        T[:,0,scalar,:w] = -2*mw*mz/v*vec*b.metric
    if len(group)==2:
        c = legs[group[1]]
        if a.field==c.field=="h":
            diagonal(mass[None,None,:]/v**2)
        elif "h" not in (a.field,c.field):
            number = -2*Q(a.field)*Q(c.field)
            diagonal(b.dot(a.pol,c.pol).reshape(-1,1,1)*number)
        elif "Z" in (a.field,c.field):
            mixing((c.pol if a.field=="h" else a.pol)/v)
        return T
    if a.field=="h":
        diagonal(mass[None,None,:]/v)
        T[:,0,:w,scalar] = -2*mw/v*a.p
        T[:,0,scalar,:w] = -2*mw/v*a.p*b.metric
    else:
        charge = Q(a.field)
        D = np.vstack([2*shift+a.p,2*np.eye(4)])
        diagonal(b.dot(a.pol,D)[:,:,None]*charge)
        spin = a.p[:,None]*(a.pol*b.metric)[:,None,:]-a.pol[:,:,None]*(a.p*b.metric)
        T[:,0,:w,:w] += 2*charge[0]*spin
        if a.field=="Z":
            mixing(a.pol)
    return T


def boson_trace(moments,legs,groups):
    """The virtual charged states share the mass MW at quantum gauge parameter one."""
    shape = tuple(len(h.pol) for h in legs)
    shifts,I = moments(legs,groups,mw)
    links = [charged_link(legs,block,shift) for block,shift in zip(groups,np.roll(shifts,1,axis=0))]
    # Include the two charged ghosts, then the D−4 spin multiplicity
    # multiplying the pole of an orbital W with its spin term omitted.
    links[-1][:,:,5,5] *= -2
    value = loop_trace(links,I)
    value[1] += loop_trace([L[:,:,5:,5:] for L in links],I)[0]
    order = tuple(i for group in groups for i in group)
    value = value.reshape(2,*[shape[i] for i in order])
    return value.transpose([0,*[order.index(i)+1 for i in range(len(legs))]])/(16*pi*pi)


def subprocess(moments,legs,rotate):
    loops = [[],[]]
    for order in cyclic(legs,rotate):
        loops[0].append(fermion_trace(moments,legs,order))
    for groups in partitions(legs,rotate):
        loops[1].append(boson_trace(moments,legs,groups))
    scale = max(np.max(abs(term[1])) for line in loops for term in line)
    return np.array([sum(line) for line in loops]),scale


def reducible(moments,event,rotate):
    """Neutral tree junctions, including the longitudinal Z term."""
    legs = event.legs
    result = np.zeros((2,2,*event.shape),complex)
    for i,j in combinations(range(4),2):
        a,c = legs[i],legs[j]
        if "A" in (a.field,c.field):
            continue
        p = a.p+c.p
        s = b.dot(p,p)
        r,t = [k for k in range(4) if k not in (i,j)]
        if a.field==c.field:
            middle = Leg("h",p,s,np.ones((1,4)))
            if a.field=="h":
                coefficient = np.array([[3*mh**2/v]])
            else:
                coefficient = -2*mz*mz/v*b.dot(a.pol,c.pol)
            coefficient /= s-mh**2
        else:
            Z = a if a.field=="Z" else c
            projected = Z.pol-b.dot(Z.pol,p)[:,None]*p/mz**2
            middle = Leg("Z",p,s,2*mz*mz/v*projected/(s-mz*mz))
            coefficient = None
        raw,_ = subprocess(moments,(legs[r],legs[t],middle),rotate)
        if coefficient is not None:
            row = raw[...,0,None,None]*coefficient
        else:
            row = raw.reshape(*raw.shape[:-1],event.shape[i],event.shape[j])
        order = (r,t,i,j)
        result += row.transpose([0,1,*[order.index(k)+2 for k in range(4)]])
    return result


def evaluate(moments,event,rotate):
    box,scale = subprocess(moments,event.legs,rotate)
    exchange = reducible(moments,event,rotate)
    total = box+exchange
    uv = np.max(abs(total[:,0]))
    ward = max((abs(np.take(total[:,1],axis.index("q"),axis=k+1)).max()
                for k,axis in enumerate(event.labels) if "q" in axis),default=0.)
    forbidden = 0.
    if event.name.count("h")%2:
        forbidden = np.max(abs(total[1]))
        if "Z" not in event.name:
            forbidden = max(forbidden,np.max(abs(total[0])))
    return np.stack((box[:,1],exchange[:,1])),np.array([uv,ward,forbidden])/scale,scale


def generate(folder,output):
    b.check_trace()
    moments = Moments(folder)
    linear,circular,errors = [],[],[]
    for name,(E,z) in product(fields,b.grid):
        event = Event(name,E,z)
        result,check,scale = evaluate(moments,event,False)
        repeat,other,_ = evaluate(moments,event,True)
        shift = np.max(abs(result-repeat))/scale
        errors.append([*np.maximum(check,other),shift])
        print(name,E,"UV, Ward, reversal, rerouting",*errors[-1],flush=True)
        total = result.sum(axis=(0,1))
        for spins in product(*event.labels):
            if "q" in spins:
                continue
            idx = tuple(ax.index(h) for ax,h in zip(event.labels,spins))
            vals = [total[idx],*result[(slice(None),slice(None),*idx)].ravel()]
            linear.append([name,E,z,mz,*spins,*[w for x in vals for w in (x.real,x.imag)]])
        labels,values = b.helicity(event,total)
        for idx in np.ndindex(values.shape):
            h = [a[j] for a,j in zip(labels,idx)]
            u = values[idx]
            circular.append([name,E,z,mz,*h,u.real,u.imag,abs(u)**2])
        N = np.prod([len(x) for x in labels[:2]])
        print("avg",np.sum(abs(values)**2)/N,"first",values.flat[0],flush=True)
    if len(linear)!=630 or len(circular)!=630 or not np.isfinite(errors).all() or np.max(errors)>1.e-8:
        raise ArithmeticError("Failed controls")
    for name,keys,data in (("reference","p1 p2 p3 p4 re im f_re f_im w_re w_im f_tree_re f_tree_im w_tree_re w_tree_im",linear),
                           ("circular","h1 h2 h3 h4 re im square",circular)):
        with (output/(name+".csv")).open("w") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(("process energy cosine mu "+keys).split())
            writer.writerows(data)
    print(len(linear),"spin choices in both bases. Max errors",np.max(errors,axis=0))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
