#!/usr/bin/env python3
"""Independent Feynman reference for ZZ to ZZ and hh at one loop."""
import argparse
import csv
from functools import lru_cache
from itertools import product
from math import sqrt
from pathlib import Path
import sys
import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"neutral-charged-reference"))
import massive as m

nu,nb,b,weak = m.nu,m.nb,m.b,m.weak
mz,mh,z,h,v,C = m.mz,m.mh,m.z,m.h,m.v,m.C
one,metric = np.eye(4),b.metric
names = ("ZZZZ","ZZhh")


class Integrals(m.Integrals):
    """Allow mixed masses at rank four in the vector and scalar boxes."""
    @lru_cache(1024)
    def opened(self,offsets,ext,masses,rotate):
        if len(masses)!=4:
            return super().opened(offsets,ext,masses,rotate)
        j = 3 if rotate else 0
        K = np.array(offsets,float)
        a,x,y = (np.roll(K,-j,axis=0)-K[j])[1:]
        inv = (*np.roll(ext,-j),b.dot(x,x),b.dot(y-a,y-a))
        I = self.box(tuple(map(tuple,(a,x,y))),inv,tuple(np.roll(masses,-j)))
        return -K[j],I


def cyclic_product(arrays,I):
    """Unlike the charged boxes, the two open corners can have unequal size."""
    if len(arrays)<4:
        return nb.loop_trace(arrays,I)
    A,B,D,E = arrays
    left = np.einsum("bjrc,aics->abrsij",B,A)
    right = np.einsum("dlsb,ckbr->cdrskl",E,D)
    shape = [len(T) for T in arrays]
    edges = A.shape[-1]*B.shape[-2]
    first = left.reshape(-1,25)@I.reshape(2,25,25)
    first = first.reshape(2,shape[0]*shape[1],edges*25)
    return (first@right.reshape(-1,edges*25).T).reshape((2,*shape))


def neutral_box(moments,legs,groups,rotate):
    if len(groups)<4:
        return weak.trace(moments,legs,groups,False,rotate)
    order = [gp[0] for gp in groups]
    kin = [legs[i].p for i in order]
    S = np.roll(np.cumsum(kin,axis=0),1,axis=0)
    S[0] = 0.
    links = [weak.neutral_link(legs,gp,k-S[3 if rotate else 0]) for gp,k in zip(groups,S)]
    # The neutral ghost has no Z insertion. A purely orbital neutral
    # vector in the extra spin dimensions has no Z insertion either.
    choices = {mz:np.arange(5),mh:np.array([5])}
    value = 0.
    for masses in product(choices,repeat=4):
        arrays = [np.take(np.take(links[j],choices[masses[(j+1)%4]],axis=-2),
                          choices[masses[j]],axis=-1) for j in range(4)]
        if any(not x.any() for x in arrays):
            continue
        inv = tuple(legs[i].inv for i in order)
        _,I = moments.opened(tuple(map(tuple,S)),inv,masses,rotate)
        value = value+cyclic_product(arrays,I)
    return .5*C*value.transpose([0,*[order.index(k)+1 for k in range(4)]])


def extract_masses(moments):
    return {k:t[:2] for k,t in m.constants(moments).items()}


def signed_energy(moments,source,s,rotate,along=False):
    """Project the two-point tensor in a rest or a spacelike frame."""
    axis = 0 if s>0 else 3
    k = sqrt(abs(s))*one[axis]
    e = one[axis if along or source=="h" else 1][None]
    legs = [nb.Leg(source,sign*k,s,e) for sign in (1,-1)]
    self_energy = sum(weak.trace(moments,legs,groups,charged,rotate)[:,0,0]
                      for groups,charged in product((((0,),(1,)),((0,1),)),(True,False)))
    if along:
        # The two transverse vector-current terms drop out.
        self_energy *= -metric[axis]
        model = m.ch.common(1)[0]
        for f,(M,Q,t) in m.ch.species.items():
            if M:
                B = model.bubble(m.ew.mp.mpf(s),M*M,M*M).value
                self_energy -= weak.as_array(B*2*m.ch.colors[f]*m.ew.C*m.ew.z*M*M/m.ew.vev**2)
    else:
        self_energy += weak.closed(source,s)
        if source=="Z" and s<0:
            # The massless bubble here uses log(mu^2/|s|)+2, while
            # weak.closed continued log(mu^2/s)+2+i*pi across s=0.
            # The difference 2*pi*i occurs once per massless neutrino.
            self_energy[1] -= 2j*np.pi*(3*4/3*C*(mz/v)**2/2)*s
            if abs(self_energy[1].imag)>1.e-11*abs(s):
                raise ArithmeticError("Spacelike two-point cut")
    return self_energy


def source(moments,legs,q,source,shifts,rotate):
    """Proper three-point function and parameter variation on one side."""
    k2 = b.dot(q,q)
    a,c = legs
    pol = one[:1] if source=="h" else one
    three = (*legs,nb.Leg(source,-q,k2,pol))
    name = "".join(s.field for s in three)
    if name=="hhh":
        zeroth = np.array([[[-3*h/v]]])
        variation = shifts["cubic"]-shifts["v"]
        terms = nb.subprocess(moments,three,rotate)[0].sum(axis=0)
        terms[1] += 12*C*sum(nb.color[f]*M**4/v**3 for f,M in nb.masses.items())
        for groups in nb.partitions(three,False):
            terms += weak.trace(moments,three,groups,False,rotate)
    else:
        zeroth = 2*z/v
        if source=="h":
            zeroth = zeroth*b.dot(a.pol,c.pol)[:,:,None]
        elif a.field=="Z":
            zeroth = zeroth*(a.pol*metric)[:,None,:]
        else:
            zeroth = zeroth*(c.pol*metric)[None,:,:]
        variation = shifts["z"]/z-shifts["v"]
        i,j = [k for k,h0 in enumerate(name) if h0=="Z"]
        order = (i,name.index("h"),j)
        terms = weak.hzz_vertex(moments,[three[k] for k in order],rotate)
        terms = terms.transpose([0,*[1+order.index(k) for k in range(3)]])
    return zeroth,terms+m.times(variation,zeroth)


def factorized(moments,legs,shifts,rotate):
    a,c,d,f = legs
    q = a.p+c.p
    s = b.dot(q,q)
    kind = "h" if a.field==c.field else "Z"
    X,U = source(moments,(a,c),q,kind,shifts,rotate)
    Y,V = source(moments,(d,f),-q,kind,shifts,rotate)
    if kind=="h":
        K = np.array([[-1/(s-h)]])
        change = m.times(-(signed_energy(moments,kind,s,rotate)-shifts["h"])/(s-h),K)
    else:
        L = -np.outer(q,q)/(s*z)
        T = (np.diag(metric)-np.outer(q,q)/s)/(s-z)
        K = L+T
        change = m.times((signed_energy(moments,kind,s,rotate,True)-shifts["z"])/z,L)
        change -= m.times((signed_energy(moments,kind,s,rotate)-shifts["z"])/(s-z),T)
    def join(A,B,D):
        return np.einsum("...abi,...ij,...cdj->...abcd",A,B,D)
    return join(X,K,Y),join(U,K,Y)+join(X,K,V)+join(X,change,Y)


def evaluate(moments,event,rotate):
    legs = event.legs
    shifts = extract_masses(moments)
    tree = np.zeros(event.shape)
    total = nb.subprocess(moments,legs,rotate)[0].sum(axis=0)
    for groups in nb.partitions(legs,False):
        total += neutral_box(moments,legs,groups,rotate)
    if event.name=="ZZhh":
        tree += 2*z/v**2*b.dot(legs[0].pol,legs[1].pol)[:,:,None,None]
        total += m.times(shifts["z"]/z-2*shifts["v"],tree)
    for order in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        X,Y = factorized(moments,[legs[i] for i in order],shifts,rotate)
        back = [order.index(i) for i in range(4)]
        tree += X.transpose(back)
        total += Y.transpose([0,*[j+1 for j in back]])
    total += m.times(sum(shifts[g.upper()*2] for g in event.name)/2,tree)
    return tree,np.concatenate([total,np.zeros_like(total[:1])])


def save(output,filename,rows,labels):
    with (output/(filename+".csv")).open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(("process energy cosine mu "+labels+" born_re born_im ir_re ir_im re im").split())
        writer.writerows(rows)


def add(rows,event,labels,tree,V):
    for key in np.ndindex(tree.shape):
        spins = [axis[j] for axis,j in zip(labels,key)]
        if "q" in spins:
            continue
        values = [tree[key],V[2][key],V[1][key]]
        rows.append([event.name,event.E,event.z,mz,*spins,*[r for x in values for r in (x.real,x.imag)]])


def basis(event,tree,V,rows,circular,averages):
    add(rows,event,event.labels,tree,V)
    labels,T = b.helicity(event,tree)
    loop = np.array([b.helicity(event,i)[1] for i in V])
    add(circular,event,labels,T,loop)
    N = np.prod([len(x) for x in labels[:2]])
    B = np.vdot(T,T).real/N
    finite,ir = [2*np.vdot(T,t)/N for t in loop[1:]]
    print(event.name,event.E,"averaged",B,finite,ir,flush=True)
    averages.append([event.name,event.E,event.z,mz,B,ir.real,ir.imag,finite.real,finite.imag])


def tables(output,rows,circular,averages):
    save(output,"reference",rows,"p1 p2 p3 p4")
    save(output,"circular",circular,"h1 h2 h3 h4")
    with (output/"averaged.csv").open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow("process energy cosine mu born ir_re ir_im re im".split())
        writer.writerows(averages)


def generate(folder,output):
    moments = Integrals(folder)
    rows,circular,averages,errors = [],[],[],[]
    for name,(E,x) in product(names,b.grid):
        event = nb.Event(name,E,x)
        tree,V = evaluate(moments,event,False)
        _,other = evaluate(moments,event,True)
        errors.append(np.array([abs(V[0]).max(),abs(V-other).max()])/np.linalg.norm(tree))
        print(name,E,"UV and routing",*errors[-1],flush=True)
        basis(event,tree,V,rows,circular,averages)
    print("Rows",len(rows),"maximum errors",np.max(errors,axis=0))
    if len(rows)!=270 or len(circular)!=270 or not np.isfinite(errors).all() or np.max(errors)>1.e-9:
        raise ArithmeticError("Failed checks")
    tables(output,rows,circular,averages)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
