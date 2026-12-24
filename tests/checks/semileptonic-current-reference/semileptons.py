#!/usr/bin/env python3
"""Independent model-1 charged-current annihilations with quarks at one end."""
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
sys.path.insert(0,str(here.parent/'leptonic-current-reference'))
import leptons as lep

ww,ew,ch,ref = lep.ww,lep.ew,lep.ch,lep.ref
ex,lower,weak = lep.ex,lep.lower,lep.weak
g2_cf = float(4*ch.inputs["GG"]**2/3)


class States:
    """Particle first, then antiparticle. The two energies differ."""
    def __init__(self,field,energy,angle,incident):
        up = "n"+field.lower() if incident else field.lower()
        down = ch.partners[up]
        self.names = (up,down) if field.islower() else (down,up)
        self.couplings = tuple(map(ch.species64,self.names))
        m,M = self.mass = tuple(entry[0] for entry in self.couplings)
        E = (energy*energy+m*m-M*M)/(2*energy)
        p = sqrt((E+m)*(E-m))
        self.p = np.array([E,p*sqrt(1-angle*angle),0.,p*angle])
        self.q = np.array([energy,0.,0.,0.])-self.p
        self.spin = ref.external(E,m,angle)[0],ref.external(energy-E,M,angle)[1]
        self.field,self.angle = field,angle


def exchanges(beam,final):
    # The neutral exchange at the lepton end can be a photon or h
    # only when it touches the charged lepton, never the neutrino.
    for order in (0,1):
        names = ("A","Z","h") if beam.mass[order] else ("Z",)
        mi = beam.mass[order]
        for name,near in product(names,(True,False)):
            X,Y = ("W",name) if order else (name,"W")
            mf = final.mass[order if near else 1-order]
            if mf or name=="Z":
                yield X,Y,near,mi,mf


def boxes(tensor,beam,final,energy,reverse):
    result = np.zeros((3,2,2,2,2),complex)
    P = beam.p+beam.q
    m,M = beam.mass
    n,N = final.mass
    def spins(name):
        return list(enumerate(ww.metric)) if name=="A" else lower.polarizations(name)

    for X,Y,near,mi,mf in exchanges(beam,final):
        target,sign = (final.p,1) if near else (final.q,-1)
        x,y = ch.v.mass[X],ch.v.mass[Y]
        first,last = m*m,M*M
        c,d = (N*N,n*n) if near else (n*n,N*N)
        r,l,flow = beam.p,target,-1
        if reverse:
            r,l,flow = -beam.q,target-P,1
            first,last,c,d = last,first,d,c
            x,y = y,x
        ri,rf = flow*r,flow*l
        s = energy**2
        delta = beam.p-target
        moments = [
            tensor([-P,rf],[s,c,d],[x,y,mf]),
            tensor([-P,ri],[s,last,first],[x,y,mi]),
            tensor([-P],[s],[x,y]),
            tensor([ri,-P,rf],[first,last,c,d,s,ww.dot(delta,delta)],[x,mi,y,mf])]
        for (i,u),(j,v) in product(spins(X),spins(Y)):
            U,V = ((X,i),(Y,j)) if near else ((Y,j),(X,i))
            tail = lower.endpoint((X,i),beam.spin[0],beam.p,-1,m,mi,m,*beam.couplings[0][1:])
            head = lower.endpoint((Y,j),beam.spin[1],beam.q,1,M,M,mi,*beam.couplings[1][1:])
            row = lower.endpoint(U,final.spin[0],final.p,-1,n,n,mf,*final.couplings[0][1:])
            col = lower.endpoint(V,final.spin[1],final.q,1,N,mf,N,*final.couplings[1][1:])
            hi,qi = lower.shifted(lower.divide(head,tail,mi),r,flow)
            hf,qf = lower.shifted(lower.divide(row,col,mf),sign*l,sign*flow)
            for I,(L,R) in zip(moments,((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                result += u*v*np.einsum("aji,vab,bkl->vijkl",L,I,R)
    return ww.C*result


def vertex(tensor,states,incident,energy,scale,rotate):
    f,g = states.names
    pair = [(states.spin[0],states.p),(states.spin[1],-states.q)]
    if incident:
        pair.reverse()
        f,g = g,f
    left,right = ch.species64(f),ch.species64(g)
    axes = lep.Axes(states.angle,rotate)
    B = np.array([pair[0][0][0].T.conj()@ww.matrix(axis)@pair[1][0][0]
                  for axis in axes.vectors])*ww.gw
    V = ch.two_fermions(tensor,"W",energy,"Z",left,left,pair,axes.vectors,right)
    Q = np.zeros_like(V)
    if all(states.mass):
        V += ch.two_fermions(tensor,"W",energy,"h",left,left,pair,axes.vectors,right)
        photon = ch.two_fermions(tensor,"W",energy,"A",left,left,pair,axes.vectors,right)
        V += photon
        Q += photon*(g2_cf/(ww.e**2*left[1]*right[1]))
        delta = (weak.residue(f,scale,True)+weak.residue(g,scale,True))/2
        Q += ch.ct_array(delta)[:,None,None,None]*B
    for name in ("A","Z","h"):
        for X,Y in (("W",name),(name,"W")):
            V += ex.triangle_bosons(tensor,energy**2,left,right,pair,axes,X,Y)
    _,ct = ch.common(scale)
    change = ct["de_over_e"]-ct["ds_over_s"]+(weak.residue(f,scale,False)+weak.residue(g,scale,False))/2
    V += ch.ct_array(change)[:,None,None,None]*B
    def rotate_back(current):
        global_frame = np.einsum("ij,...jab->...iab",axes.vectors.T,current)
        return global_frame.swapaxes(-1,-2) if incident else global_frame
    return rotate_back(B),rotate_back(V),rotate_back(Q)


def amplitude(initial,final,box,energy,scale):
    tree,ew = lep.amplitude(initial[:2],final[:2],box,energy,scale)
    # Only the line with two massive quarks has a color correction.
    A,G = initial[0],final[2]
    F,B = initial[2],final[0]
    T = -np.einsum("aij,zakl->zijkl",A[1:],G[:,1:])-np.einsum("zaij,akl->zijkl",F[:,1:],B[1:])
    L = np.einsum("ij,zkl->zijkl",A[0],G[:,0])+np.einsum("zij,kl->zijkl",F[:,0],B[0])
    return tree,ew,T/(energy**2-ww.w)-L/ww.w


def soft(beam,final):
    # Positive-energy momenta. Charges include an extra sign for the beam.
    slot = 1 if beam.mass[1] else 0
    q = [beam.couplings[slot][1]*(1 if slot else -1),
         final.couplings[0][1],-final.couplings[1][1]]
    p = [(beam.p,beam.q)[slot],final.p,final.q]
    m = [beam.mass[slot],*final.mass]
    if abs(sum(q))>1.e-14:
        raise ArithmeticError("Nonconserving charges")
    def eikonal(i,j):
        R = ww.dot(p[i],p[j])/(m[i]*m[j])
        return (acosh(R)-(1j*pi if i else 0))/sqrt(1-1/R**2)
    U = -sum(v*v for v in q)-2*sum(q[i]*q[j]*eikonal(i,j) for i,j in ((0,1),(0,2),(1,2)))
    return ww.C*ww.e**2*U,2*ww.C*g2_cf*(eikonal(1,2)-1)


def generate(folder,output,inverse=False):
    rows,checks,previous,conjugates = [[],[]],[],{},{}
    flavors = [*product('eml','uct'),*product('EML','UCT')]
    if inverse:
        flavors = [(q,l) for l,q in flavors]
    for scale in (1,2):
        _,tensor = ex.integrals(folder/"ew-weak-lower-reference.so",scale)
        tasks = []
        for (i,j),(E,x) in product(flavors,lep.grid):
            a,b = States(i,E,1.,not inverse),States(j,E,x,inverse)
            box = boxes(tensor,a,b,E,False)
            repeat = boxes(tensor,a,b,E,True)
            tasks.append((a,b,box,abs(box-repeat).max(),E,x))
        library = folder/"ew-ww-current-reference.so"
        tensor = ww.tensors(library)
        if scale!=1:
            lib = ct.CDLL(str(library.resolve()))
            lib.start.argtypes = [ct.c_double]
            lib.start.restype = ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ArithmeticError("Expected binary128 COLLIER")

        @lru_cache(None)
        def current(name,incident,E,x):
            states = States(name,E,x,incident!=inverse)
            A = vertex(tensor,states,incident,E,scale,False)
            B = vertex(tensor,states,incident,E,scale,True)
            for left,right in zip(A,B):
                np.testing.assert_allclose(left,right,rtol=1.e-11,atol=1.e-11)
            return A

        for a,b,box,routing,E,x in tasks:
            i,j = a.field,b.field
            initial = current(i,True,E,1.)
            final = current(j,False,E,x)
            raw = amplitude(initial,final,box,E,scale)
            # In the charge-reversed channel list the antineutrino and
            # anti-up quark first. The integrals have already been evaluated.
            if i.isupper():
                raw = [v.swapaxes(-1,-2).swapaxes(-3,-4) for v in raw]
            B = raw[0]
            norm = np.linalg.norm(B)
            if not norm or not np.isfinite(B).all():
                raise ValueError("Invalid tree")
            off = np.ones(B.shape,bool)
            if inverse:
                off[:,:,int(j.isupper()),:] = False
            else:
                off[int(i.isupper()),:,:,:] = False
            poles = soft(b,a) if inverse else soft(a,b)
            for k,((uv,finite,ir),prediction) in enumerate(zip(raw[1:],poles)):
                inactive = max(abs(A[off]).max() for A in [B,uv,ir,finite])
                key = i,j,E,k
                delta = 0. if scale==1 else abs(finite-previous[key]-log(4)*ir).max()
                previous[key] = finite
                cp = 0.
                for idx in np.ndindex(B.shape):
                    if off[idx]:
                        continue
                    hs = tuple(2*s-1 for s in idx)
                    value = np.array([B[idx],ir[idx],finite[idx]])
                    if i.islower():
                        conjugates[(i,j,E,k,hs)] = value
                    else:
                        partner = conjugates[i.lower(),j.lower(),E,k,tuple(-s for s in hs)]
                        cp = max(cp,abs(value-np.prod(hs)*partner).max())
                    rows[k].append([i,j,E,x,scale*sqrt(ww.z),*hs,B[idx].real,
                                    ir[idx].real,ir[idx].imag,finite[idx].real,finite[idx].imag])
                errors = np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-prediction*B).max(),
                                   inactive,delta,routing,cp])/norm
                checks.append(errors)
                factor = 1/12 if inverse else 3/2
                print(i,j,E,scale,k,"avg",factor*norm**2,2*factor*np.sum(B*ir),2*factor*np.sum(B*finite),
                      "errors",*errors,flush=True)
    worst = np.max(checks,axis=0)
    print(list(map(len,rows)),"signed spins. Max phase, UV, soft, forbidden, scale, route and CP / tree norm",*worst)
    if not np.isfinite(worst).all() or max(worst)>1.e-10:
        raise ArithmeticError("Failed charged-current controls")
    for name,data in zip(("ew","qcd"),rows):
        if len(data)!=576 or not np.isfinite([r[2:] for r in data]).all():
            raise ValueError("Missing or invalid rows")
        with (output/(name+".csv")).open("w") as stream:
            table = csv.writer(stream,lineterminator='\n')
            table.writerow("beam field energy cosine mu h1 h2 h3 h4 born ir_re ir_im re im".split())
            table.writerows(data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--inverse",action="store_true")
    args = parser.parse_args()
    generate(args.folder,args.output,args.inverse)
