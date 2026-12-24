#!/usr/bin/env python3
"""Signed W exchange between two different lepton generations."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import permutations,product
from math import acosh, comb, log, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"exchange-pair-reference"))
import exchange as ex

ww,ew,ch,mp,ref = ex.ww,ex.ew,ex.ch,ex.mp,ex.ref
lower,weak = ex.lower,ex.weak
families = list(permutations("eml",2))
grid = [(500.,.4),(800.,-.27)]


class States:
    """First spinor is the neutrino, second the outgoing or incident antilepton."""
    def __init__(self,field,energy,angle):
        m = self.mass = ch.species64(field)[0]
        p = (energy**2-m*m)/(2*energy)
        self.p = np.array([p,p*sqrt(1-angle*angle),0.,p*angle])
        self.q = np.array([energy,0.,0.,0.])-self.p
        self.neutrino = ref.external(p,0.,angle)[0]
        self.charged = ref.external(energy-p,m,angle)[1]
        self.field,self.angle = field,angle


def boxes(tensor,beam,final,energy,reverse):
    """Calculate each pair of exchanged bosons for both open-line orders."""
    result = np.zeros((3,2,2,2,2),complex)
    m,n = beam.mass,final.mass
    a,b,s = m*m,n*n,energy**2
    P = beam.p+beam.q
    def spins(name):
        return list(enumerate(ww.metric)) if name=="A" else lower.polarizations(name)

    paths = [("W",N,True,m,n) for N in ("A","Z","h")]
    paths += [("W","Z",False,m,0.),("Z","W",True,0.,0.),("Z","W",False,0.,n)]
    for X,Y,near,mi,mf in paths:
        target,sign = (final.p,1) if near else (final.q,-1)
        x,y = ch.v.mass[X],ch.v.mass[Y]
        first,last = 0.,a
        c,d = (b,0.) if near else (0.,b)
        r,l,flow = beam.p,target,-1
        if reverse:
            r,l,flow = -beam.q,target-P,1
            first,last,c,d = last,first,d,c
            x,y = y,x
        ri,rf = flow*r,flow*l
        delta = beam.p-target
        moments = [
            tensor([-P,rf],[s,c,d],[x,y,mf]),
            tensor([-P,ri],[s,last,first],[x,y,mi]),
            tensor([-P],[s],[x,y]),
            tensor([ri,-P,rf],[first,last,c,d,s,ww.dot(delta,delta)],[x,mi,y,mf])]
        for (i,u),(j,v) in product(spins(X),spins(Y)):
            U,V = ((X,i),(Y,j)) if near else ((Y,j),(X,i))
            tail = lower.endpoint((X,i),beam.neutrino,beam.p,-1,0.,mi,0.,0.,.5)
            head = lower.endpoint((Y,j),beam.charged,beam.q,1,m,m,mi,-1.,-.5)
            row = lower.endpoint(U,final.neutrino,final.p,-1,0.,0.,mf,0.,.5)
            col = lower.endpoint(V,final.charged,final.q,1,n,mf,n,-1.,-.5)
            hi,qi = lower.shifted(lower.divide(head,tail,mi),r,flow)
            hf,qf = lower.shifted(lower.divide(row,col,mf),sign*l,sign*flow)
            for I,(L,R) in zip(moments,((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                result += u*v*np.einsum("aji,vab,bkl->vijkl",L,I,R)
    return ww.C*result


def closed(s,a,b,mu2):
    """Parameter moments of the closed fermion doublet above threshold."""
    disc = (s-a-b)**2-4*a*b
    if not s>(mp.sqrt(a)+mp.sqrt(b))**2:
        raise ValueError("These reference points must be above every doublet threshold")
    r,t = ((s+a-b+z*mp.sqrt(disc))/(2*s) for z in (-1,1))

    def log_moment(x,n):
        def primitive(y,j):
            return y**(j+1)*(mp.log(abs(y))-mp.mpf(1)/(j+1))/(j+1) if y else 0
        return sum(comb(n,j)*x**(n-j)*(primitive(1-x,j)-primitive(-x,j)) for j in range(n+1))

    def integral(n):
        val = ((mp.log(mu2/s)+1j*mp.pi*(t**(n+1)-r**(n+1)))/(n+1)
               -log_moment(r,n)-log_moment(t,n))
        return ew.Terms(mp.mpf(1)/(n+1),0,val)
    I,J,K = map(integral,range(3))
    longitudinal = -a*I+(a-b)*J
    return longitudinal+2*s*(J-K),longitudinal


@lru_cache(None)
def propagator(energy,scale):
    u,ct = ch.common(scale)
    s = mp.mpf(energy)**2
    transverse = u.sigma("WW",s)
    longitudinal = ex.bosonic_L(u,s)
    for up,down,_,_ in ch.doublets:
        a,b = (ch.species[k][0]**2 for k in (up,down))
        weight = ch.colors[up]*ew.C*(ew.e/ew.sw)**2
        T,L = closed(s,a,b,u.mu2)
        transverse += weight*T
        longitudinal += weight*L
    dm = ct["dM2_W"]
    for pole in (True,False):
        z = ch.closed(scale,pole)
        shift = 2*ew.w*(z["dv_over_v"]-z["ds_over_s"]+z["de_over_e"])
        dm += ew.Terms(shift,0,0) if pole else ew.Terms(0,0,shift)
    def terms(x):
        return np.array([complex(z) for z in (x.uv,x.finite,x.ir)])
    return terms(transverse-dm),terms(longitudinal-dm)


class Axes:
    def __init__(self,x,rotate):
        self.vectors = ch.b.axes(x,rotate)
    def to_frame(self,p):
        return self.vectors@p


def vertex(tensor,states,incident,energy,scale,rotate):
    n,f = "n"+states.field,states.field
    pair = [(states.neutrino,states.p),(states.charged,-states.q)]
    if incident:
        pair.reverse()
        n,f = f,n
    left,right = ch.species64(n),ch.species64(f)
    axes = Axes(states.angle,rotate)
    B = np.array([pair[0][0][0].T.conj()@ww.matrix(axis)@pair[1][0][0]
                  for axis in axes.vectors])*ww.gw
    V = ch.two_fermions(tensor,"W",energy,"Z",left,left,pair,axes.vectors,right)
    for name in ("A","Z","h"):
        for X,Y in (("W",name),(name,"W")):
            V += ex.triangle_bosons(tensor,energy**2,left,right,pair,axes,X,Y)
    u,ct = ch.common(scale)
    change = ct["de_over_e"]-ct["ds_over_s"]+(weak.residue(n,scale,False)+weak.residue(f,scale,False))/2
    V += ch.ct_array(change)[:,None,None,None]*B

    def global_frame(current):
        rotated = np.einsum("ij,...jab->...iab",axes.vectors.T,current)
        return rotated.swapaxes(-1,-2) if incident else rotated
    return global_frame(B),global_frame(V)


def amplitude(initial,final,box,energy,scale):
    A,U = initial
    B,V = final
    shiftT,shiftL = propagator(energy,scale)
    def split(x,y):
        T = -np.einsum("...aij,...akl->...ijkl",x[...,1:,:,:],y[...,1:,:,:])
        L = np.einsum("...ij,...kl->...ijkl",x[...,0,:,:],y[...,0,:,:])
        return T,L
    s = energy**2
    def pair(T,L):
        return T/(s-ww.w)-L/ww.w
    T,L = split(A,B)
    tree = pair(T,L)
    total = box+pair(*split(U,B))+pair(*split(A,V))
    total -= shiftT[:,None,None,None,None]*T/(s-ww.w)**2+shiftL[:,None,None,None,None]*L/ww.w**2
    return tree,total


def generate(folder,path,conjugate=False):
    if conjugate:
        # Generate both open lines directly in particle, antiparticle
        # order. The charged particle is now first on each line.
        sys.path.insert(0,str(here.parent/'semileptonic-current-reference'))
        import semileptons as negative
        def states_for(name,E,x):
            return negative.States(name.upper(),E,x,True)
        def project(*args):
            return negative.vertex(*args)[:2]
        evaluate_boxes = negative.boxes
    else:
        states_for,project,evaluate_boxes = States,vertex,boxes
    rows,checks,previous = [],[],{}
    for scale in (1,2):
        _,tensor = ex.integrals(folder/"ew-weak-lower-reference.so",scale)
        tasks = []
        for (i,j),(E,x) in product(families,grid):
            a,b = states_for(i,E,1.),states_for(j,E,x)
            box = evaluate_boxes(tensor,a,b,E,False)
            repeat = evaluate_boxes(tensor,a,b,E,True)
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
            states = states_for(name,E,x)
            A,B = project(tensor,states,incident,E,scale,False)
            C,D = project(tensor,states,incident,E,scale,True)
            np.testing.assert_allclose([*A,*B[1]],[*C,*D[1]],rtol=1.e-11,atol=1.e-11)
            return A,B

        for a,b,box,routing,E,x in tasks:
            i,j = a.field,b.field
            initial = current(i,True,E,1.)
            final = current(j,False,E,x)
            raw = amplitude(initial,final,box,E,scale)
            if conjugate:
                # Return the physical neutrino-first convention only after integration.
                raw = [v.swapaxes(-1,-2).swapaxes(-3,-4) for v in raw]
            B,(uv,finite,ir) = raw
            norm = np.linalg.norm(B)
            if not norm or not np.isfinite([B,uv,ir,finite]).all():
                raise ValueError("Invalid amplitude")
            r = (ww.dot(a.p,b.p)/(a.mass[0]*b.mass[0]) if conjugate else ww.dot(a.q,b.q)/(a.mass*b.mass))
            soft = 2*ww.C*ww.e**2*(acosh(r)/sqrt(1-1/r**2)-1)
            off = np.ones(B.shape,bool)
            off[int(conjugate),:,int(conjugate),:] = False
            inactive = max(abs(A[off]).max() for A in [B,uv,ir,finite])
            key = i,j,E
            delta = 0. if scale==1 else abs(finite-previous[key]-log(4)*ir).max()
            previous[key] = finite
            errors = np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-soft*B).max(),
                               inactive,delta,routing])/norm
            checks.append(errors)
            print(i,j,E,scale,"average",norm**2/2,np.sum(B*ir),np.sum(B*finite),"errors",*errors,flush=True)
            for idx in np.ndindex(B.shape):
                if off[idx]:
                    continue
                rows.append([i,j,E,x,scale*sqrt(ww.z),*(2*k-1 for k in idx),B[idx].real,
                             ir[idx].real,ir[idx].imag,finite[idx].real,finite[idx].imag])
    worst = np.max(checks,axis=0)
    print(len(rows),"signed spins. Max phase, UV, soft, forbidden, scale and routing / tree norm",*worst)
    if len(rows)!=96 or not np.isfinite(worst).all() or max(worst)>1.e-10:
        raise ArithmeticError("Failed charged-current controls")
    with path.open("w") as stream:
        table = csv.writer(stream,lineterminator="\n")
        table.writerow("beam field energy cosine mu h1 h2 h3 h4 born ir_re ir_im re im".split())
        table.writerows(rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument('--conjugate', action='store_true')
    args = parser.parse_args()
    generate(args.folder,args.output,args.conjugate)
