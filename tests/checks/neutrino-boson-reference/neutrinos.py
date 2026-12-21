#!/usr/bin/env python3
"""Independent Feynman amplitudes for neutral bosons to massless neutrino pairs."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import permutations,product
from math import pi,sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"neutral-boson-reference"))
import neutral_bosons as nb

b = nb.b
e,mw,mz,mh,v = nb.e,nb.mw,nb.mz,nb.mh,nb.v
gw,gn = sqrt(2)*mw/v,mz/v
factor = 1/(16*pi**2)
fields = ("AA","AZ","Ah","hh")
leptons = ("e","m","l")


def sigma(V,bar=False):
    return np.einsum("...i,iab->...ab",V,b.adj if bar else b.sigma)


def right_edge(K,m,entry,exit):
    """First chiral propagator, without applying a neutral vertex."""
    poly = np.zeros((5,2,2),complex)
    if entry==exit:
        poly[1:] = b.sigma if exit else b.adj
        poly[0] = sigma(K,not exit)
    else:
        poly[0] = m*b.identity
    return poly


class Event:
    def __init__(self,name,E,z):
        base = nb.Event(name+"AA",E,z)
        self.name,self.E,self.z = name,E,z
        self.labels = base.labels[:2]
        self.legs = base.legs[:2]
        self.shape = base.shape[:2]
        self.p,self.r = -base.legs[2].p,base.legs[3].p
        c,d = sqrt((1+z)/2),sqrt((1-z)/2)
        self.bra,self.ket = sqrt(E)*np.array([[-d,c],[c,d]])
    def contract(self,A):
        return np.einsum("i,...ij,j->...",self.bra,A,self.ket)


class Integrals(nb.Moments):
    def __init__(self,folder):
        super().__init__(folder)
        lib = ct.CDLL(str((folder/"box.so").resolve()))
        real = np.ctypeslib.ndpointer(float,flags="C_CONTIGUOUS")
        lib.moments.argtypes = [ct.c_int,real,real,real,np.ctypeslib.ndpointer(complex,
                                  shape=(2,5,5,5),flags="C_CONTIGUOUS")]
        lib.moments.restype = ct.c_int
        self.call = lib.moments

    @lru_cache(4096)
    def opened(self,offsets,ext,masses,rotate):
        K = np.array(offsets,float)
        count = len(masses)
        j = count-1 if rotate else 0
        ordered = np.roll(K,-j,axis=0)-K[j]
        sq = np.roll(np.square(masses),-j)
        inv = np.roll(np.array(ext),-j)
        if count==4:
            u,w = ordered[2],ordered[3]-ordered[1]
            inv = np.r_[inv,b.dot(u,u),b.dot(w,w)]
        if count==2:
            inv = inv[:1]
        table = np.zeros((2,5,5,5),complex)
        status = self.call(count,ordered[1:],inv,sq,table)
        if status or not np.isfinite(table).all():
            raise ArithmeticError(("Integral failure",status,inv,masses))
        return -K[j],table


def configurations(legs):
    """All ordered insertions on the two propagators, including contact vertices."""
    n = len(legs)
    for path in permutations(range(n)):
        for nf in range(n+1):
            yield path[:nf],tuple((j,) for j in path[nf:])
    if n==2:
        yield (),((0,1),)


def endpoints(f,mode):
    m = nb.masses[f]
    if mode:
        return np.array([4]),np.array([-sqrt(2)*m/v*b.identity])
    return np.arange(4),b.sigma*(gn if f=="nu" else gw)


def neutral_insertions(legs,groups):
    """A neutral Z link can turn into a neutral scalar between the two insertions."""
    if not groups:
        yield [mz],()
        return
    if any(legs[j].field=="A" for t in groups for j in t):
        return
    if all(legs[j].field=="h" for t in groups for j in t):
        vertices = []
        for t in groups:
            a = np.zeros((1,5,5,5))
            a[0,0,:4,:4] = 2*mz**2/v**len(t)*np.eye(4)
            vertices.append(a)
        yield [mz]*(len(groups)+1),vertices
    if len(groups)==2:
        a,c = (legs[t[0]] for t in groups)
        if a.field!=c.field:
            return
        x,y = [np.zeros((len(h.pol),5,5,5),complex) for h in (a,c)]
        if a.field=="h":
            # Z to neutral Goldstone and back.
            inner = mz
            x[:,0,4,:4] = -2j*gn*a.p*b.metric
            y[:,0,:4,4] = 2j*gn*c.p
        else:
            inner = mh
            x[:,0,4,:4] = -2*gn*mz*a.pol*b.metric
            y[:,0,:4,4] = 2*gn*mz*c.pol
        yield [mz,inner,mz],(x,y)


def line(moments,legs,f,p,r,p2,r2,rotate):
    """The outgoing neutrino receives momentum p, the other end carries r."""
    neutral = f=="nu"
    m = nb.masses[f]
    n = len(legs)
    out = np.zeros((2,*[len(h.pol) for h in legs],2,2),complex)
    if neutral and any(h.field=="A" for h in legs):
        return out
    for ff,bb in configurations(legs):
        if neutral and any(legs[j].field!="Z" for j in ff):
            continue
        nf,nbb = len(ff),len(bb)
        # Follow the fermion arrow and return along the boson line.
        U,V = [np.zeros(4)],[r]
        for j in ff:
            U.append(U[-1]+legs[j].p)
        for group in bb:
            V.append(V[-1]+nb.group_legs(legs,group)[0])
        shifts = tuple(tuple(x) for x in U+[-h for h in reversed(V)])
        ext = (*[legs[j].inv for j in ff],p2,*[nb.group_legs(legs,t)[1] for t in reversed(bb)],r2)
        paths = neutral_insertions(legs,bb) if neutral else [([mw]*(nbb+1),None)]
        for vector_masses,vertices in paths:
            masses = (*([m]*(nf+1)),*reversed(vector_masses))
            offset,table = moments.opened(shifts,ext,masses,rotate)
            if not neutral:
                vertices = []
                for i,group in enumerate(bb):
                    x = nb.charged_link(legs,group,V[i]-offset)[:,:,:5,:5]
                    x[:,1:] *= -1
                    vertices.append(x)
            # Product of boson matrices in their physical order, with
            # all uncontracted endpoint indices and Cartesian moments.
            if nbb==2:
                boson = np.einsum("ajlc,bick->bajilk",vertices[1],vertices[0])
            elif nbb==1:
                boson = vertices[0]
            else:
                boson = np.eye(5)
            labels = [*ff,*[j for t in bb for j in t]]
            dims = tuple(len(legs[j].pol) for j in labels)
            # The boson polynomial slots are first contracted into the
            # symmetric loop moments. Their order is immaterial.
            I = table[(slice(None),*(slice(None),)*(1+nf+nbb),*(0,)*(2-nf-nbb))]
            kernel = np.tensordot(I,boson,axes=(tuple(range(nf+2,nf+2+nbb)),
                                                    tuple(range(nbb,2*nbb))))
            for chirality in product(range(1 if neutral else 2),repeat=nf+2):
                right,B = endpoints(f,chirality[0])
                left,A = endpoints(f,chirality[-1])
                K = np.take(np.take(kernel,left,axis=-2),right,axis=-1)
                B = B*np.array([1.,-1.,-1.,-1.,-1.])[right,None,None]
                row = right_edge(U[0]+offset,m,*chirality[:2])
                links = []
                for i,j in enumerate(ff,1):
                    h = legs[j]
                    a,d = chirality[i:i+2]
                    c = nb.charges(h.field,f)[a]
                    links.append(c*b.link(h.pol,h.field=="h",U[i]+offset,m,a,d))
                if nf==2:
                    F = np.einsum("bkul,ajlc,ics->abijkus",links[1],links[0],row)
                elif nf==1:
                    F = np.einsum("ajuc,ics->aijus",links[0],row)
                else:
                    F = row
                P = F.reshape(-1,5**(nf+1),2,2)
                Q = K.reshape(2,5**(nf+1),-1,len(A),len(B))
                value = np.einsum("lir,xjrs,ujylk,ksb->uxyib",A,P,Q,B,optimize=True)
                value = value.reshape((2,*dims,2,2))
                value = value.transpose([0,*[labels.index(j)+1 for j in range(n)],n+1,n+2])
                if n==1 and legs[0].field!="h":
                    # UV angular continuation of the two endpoint contractions.
                    shift = nf+1-int(chirality[0])
                    value[1] -= shift*value[0]
                if n==0 and not chirality[0]:
                    value[1] -= value[0]
                out += value
    return factor*out


def uncorrected_Z(h):
    return gn*sigma(h.pol)


@lru_cache(256)
def source(moments,event,rotate):
    """Neutral three-boson source contracted with the massless neutrino current."""
    q = event.p-event.r
    current = event.contract(gn*b.sigma)*b.metric
    np.testing.assert_allclose(b.dot(q,current),0.,atol=5.e-10)
    # Compute with a real source basis, then form the complex spinor current.
    h = nb.Leg("Z",-q,event.E**2,np.eye(4))
    loops,_ = nb.subprocess(moments,(*event.legs,h),rotate)
    return np.einsum("azijb,b->zij",loops,-current/(event.E**2-mz**2))


def one_loop(moments,event,f,rotate):
    """Direct S-matrix phases use the same -i neutral interaction at each end."""
    legs,p,r = event.legs,event.p,event.r
    pieces = []
    for fermion in (f,"nu"):
        direct = line(moments,legs,fermion,p,r,0.,0.,rotate)
        pieces.append(-event.contract(direct))
        for i,j in permutations(range(2)):
            if legs[j].field!="Z":
                continue
            h,z = legs[i],legs[j]
            T = uncorrected_Z(z)
            for after in (False,True):
                k = r+(z.p if after else h.p)
                t = b.dot(k,k)
                middle = sigma(k,True)/t
                if after:
                    V = line(moments,[h],fermion,p,k,0.,t,rotate)
                    raw = np.einsum("zauv,vc,bcd->zabud",V,middle,T)
                else:
                    V = line(moments,[h],fermion,k,r,t,0.,rotate)
                    raw = np.einsum("buv,vc,zacd->zabud",T,middle,V)
                term = -event.contract(raw)
                pieces.append(term.swapaxes(1,2) if i else term)
        if event.name=="hh":
            h = nb.Leg("h",p-r,event.E**2,np.ones((1,4)))
            offshell = event.contract(line(moments,[h],fermion,p,r,0.,0.,rotate))
            pieces.append(-3*mh**2/v*offshell[:,:,None]/(event.E**2-mh**2))
    pieces.append(source(moments,event,rotate))
    return np.array(pieces)


def inspect(moments,event,f):
    rows = one_loop(moments,event,f,False)
    compare = one_loop(moments,event,f,True)
    total = rows.sum(axis=0)
    norm = max(np.max(abs(rows[:,1])),1.e-12)
    uv = abs(total[0]).max()
    ward = max((abs(np.take(total[1],a.index("q"),axis=k)).max() for k,a in enumerate(event.labels)
                if "q" in a),default=0.)
    shift = np.max(abs(rows-compare))
    values = [uv/norm,ward/norm,shift/norm]
    print(event.name,f,event.E,"UV, Ward, reroute",*values,"scale",norm,flush=True)
    return total[1],values


def generate(folder,output):
    moments = Integrals(folder)
    rows,circular,checks = [],[],[]
    for name,(E,z) in product(fields,b.grid):
        event = Event(name,E,z)
        for f in leptons:
            M,errors = inspect(moments,event,f)
            checks.append(errors)
            for spins in product(*event.labels):
                if "q" in spins:
                    continue
                idx = tuple(a.index(h) for a,h in zip(event.labels,spins))
                value = M[idx]
                rows.append([name,"n"+f,E,z,mz,*spins,-1,1,value.real,value.imag])
            labels,states = b.helicity(event,M)
            for idx in np.ndindex(states.shape):
                h = [a[j] for a,j in zip(labels,idx)]
                x = states[idx]
                circular.append([name,"n"+f,E,z,mz,*h,-1,1,x.real,x.imag,abs(x)**2])
            print("avg",np.sum(abs(states)**2)/states.size,"first",states.flat[0],flush=True)
    print(len(rows),"projections. Worst errors",np.max(checks,axis=0))
    if len(rows)!=117 or len(circular)!=117 or not np.isfinite(checks).all() or np.max(checks)>1.e-8:
        raise ArithmeticError("Failed controls")
    for name,keys,data in (("reference","p1 p2 h3 h4 re im",rows),("circular","h1 h2 h3 h4 re im square",circular)):
        with (output/(name+".csv")).open("w") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(("process field energy cosine mu "+keys).split())
            writer.writerows(data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
