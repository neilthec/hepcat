#!/usr/bin/env python3
"""Signed Feynman reference for elastic, partner and charged quark families."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product,permutations,combinations
from math import acosh,log,pi,sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
import four_quarks as s
for folder in ("semileptonic-current-reference","elastic-pair-reference"):
    sys.path.insert(0,str(s.here.parent/folder))
import elastic
import semileptons as sl

ch,ew,ref,ww = s.ch,s.ew,s.ref,s.ww
lower,weak,lep = s.lower,sl.weak,sl.lep
CF,CA,g = s.CF,s.CA,s.g
families = {"elastic":[(f,f) for f in "udcsbt"],"partners":[tuple(x) for x in s.generations],
            "charged":list(permutations("uct",2))}
cross = np.array([[1/3,4/9],[2.,-1/3]])


class Event:
    """All four spin pairs retain physical positive-energy conventions."""
    def __init__(self,group,i,j,energy,z):
        self.beam,self.field,self.E,self.z = i,j,energy,z
        self.group = group
        if group=="charged":
            a,b = sl.States(i,energy,1.,False),sl.States(j,energy,z,False)
            self.labels = (*a.names,*b.names)
            self.p = (a.p,a.q,b.p,b.q)
            self.spin = (*a.spin,*b.spin)
        else:
            self.labels = (i,i,j,j)
            self.spin = ()
            self.p = ()
            for f,x in ((i,1.),(j,z)):
                m = ch.species64(f)[0]
                k = sqrt(energy**2/4-m*m)
                p = np.array([energy/2,k*sqrt(1-x*x),0.,k*x])
                self.p += (p,p*ww.metric)
                self.spin += ref.external(energy/2,m,x)
        self.ext = tuple(map(ch.species64,self.labels))
        self.P = self.p[0]-self.p[2]
        self.t = ww.dot(self.P,self.P)


def boxes(tensor,event,t_channel,charged,reverse):
    """Cross the two middle spinors and momenta before integrating the box."""
    index = (0,2,1,3) if t_channel else (0,1,2,3)
    a,b,c,d = [event.ext[i] for i in index]
    m,M,n,N = a[0],b[0],c[0],d[0]
    spin = [event.spin[i] for i in index]
    sign = -1 if t_channel else 1
    physical = [event.p[i] for i in index]
    p,q,r,l = [k*x for k,x in zip((1,sign,sign,1),physical)]
    P = p+q
    result = np.zeros((3,2,3,2,2,2,2),complex)
    def spins(name):
        return list(enumerate(ww.metric)) if name=="A" else lower.polarizations(name)

    def endpoint(boson,state,momentum,orientation,*labels):
        # Under crossing keep the spinor identity at positive energy.
        # The longitudinal insertion still carries the directed momentum.
        factor=-1 if momentum[0]<0 else 1
        block=lower.endpoint(boson,state,factor*momentum,factor*orientation,*labels)
        return factor*block if boson[1]=="q" else block

    def routings():
        if charged:
            for X,near in product(("Z","A","h"),(True,False)):
                Y = "W"
                yield X,Y,near,m,n if near else N
                yield Y,X,near,M,N if near else n
        else:
            for X,Y,near in product(("A","Z","h"),("A","Z","h"),(True,False)):
                yield X,Y,near,m,n
            partner = ch.species64(ch.partners[event.beam])[0]
            yield "W","W",True,partner,partner

    colored=all(ch.colors[f]==3 for f in event.labels)
    for X,Y,near,mi,mf in routings():
        if charged and not (mi and mf) and 'Z' not in (X,Y):
            continue
        target,sgn = (r,1) if near else (l,-1)
        x,y = ch.v.mass[X],ch.v.mass[Y]
        first,last = m*m,M*M
        third,fourth = (N*N,n*n) if near else (n*n,N*N)
        start,end,flow = p,target,-1
        if reverse:
            start,end,flow = -q,target-P,1
            first,last,third,fourth = last,first,fourth,third
            x,y = y,x
        ri,rf = flow*start,flow*end
        inv = event.t if t_channel else event.E**2
        delta = p-target
        moments = [
            tensor([-P,rf],[inv,third,fourth],[x,y,mf]),
            tensor([-P,ri],[inv,last,first],[x,y,mi]),
            tensor([-P],[inv],[x,y]),
            tensor([ri,-P,rf],[first,last,third,fourth,inv,ww.dot(delta,delta)],[x,mi,y,mf])]
        piece = np.zeros_like(result[0,0])
        for (i,u),(j,v) in product(spins(X),spins(Y)):
            U,V = ((X,i),(Y,j)) if near else ((Y,j),(X,i))
            tail = endpoint((X,i),spin[0],p,-1,m,mi,m,*a[1:])
            head = endpoint((Y,j),spin[1],physical[1],sign,M,M,mi,*b[1:])
            row = endpoint(U,spin[2],physical[2],-sign,n,n,mf,*c[1:])
            col = endpoint(V,spin[3],l,1,N,mf,N,*d[1:])
            if j=="q":
                head *= sign
            if U[1]=="q":
                row *= sign
            hi,qi = lower.shifted(lower.divide(head,tail,mi),start,flow)
            hf,qf = lower.shifted(lower.divide(row,col,mf),sgn*end,sgn*flow)
            for I,(L,R) in zip(moments,((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                piece += u*v*np.einsum("aji,vab,bkl->vijkl",L,I,R)
        result[0,0] += piece
        convert = []
        for name,left,right in ((X,a,c if near else d),(Y,b,d if near else c)):
            if colored and name=="A":
                convert.append(g*g/(ww.e**2*left[1]*right[1]))
        result[1,1] += sum(convert)*piece
        if len(convert)==2:
            for k,w in enumerate(s.direct if near else s.crossed):
                result[2,k] += w*convert[0]*convert[1]*piece
    return ww.C*result


def breit(event,anti):
    """Boost a pair to collinear spacelike kinematics before integrating."""
    p,q = ([-event.p[1],-event.p[3]] if anti else [event.p[2],event.p[0]])
    spin = [event.spin[i] for i in ((1,3) if anti else (2,0))]
    axis = -event.P[1:]/sqrt(-event.t)
    perp = p[1:]-np.dot(axis,p[1:])*axis
    direction = perp/np.linalg.norm(perp)
    beta = np.linalg.norm(perp)/p[0]
    C,S = 1/sqrt(1-beta*beta),beta/sqrt(1-beta*beta)
    boost = np.eye(4)
    boost[0,0] = C
    boost[0,1:] = boost[1:,0] = -S*direction
    boost[1:,1:] += (C-1)*np.outer(direction,direction)
    H = sqrt((C+1)/2)
    K = S/(2*H)*np.einsum("i,ijk->jk",direction,ref.sigma[1:])
    def transform(state,k):
        return ((H*np.eye(2)+K)@state[0],(H*np.eye(2)-K)@state[1]),boost@k
    return [transform(f,k) for f,k in zip(spin,(p,q))],boost,axis[2]


def spacelike(tensor,t):
    def evaluate(shifts,inv,masses,**kwargs):
        if len(inv)!=3 or not np.isclose(inv[1],-t):
            raise ValueError("Unexpected triangle")
        return tensor(shifts,[inv[0],t,inv[2]],masses,**kwargs)
    return evaluate


def w_vertex(tensor,event,t_channel,second,scale,rotate,frame=None):
    if t_channel:
        pair,boost,z = (frame or breit)(event,second)
        t = event.t
        probe = spacelike(tensor,t)
        slots = (1,3) if second else (2,0)
    else:
        slots = (2,3) if second else (1,0)
        pair = [(event.spin[i],event.p[i]*(1 if i%2==0 else -1)) for i in slots]
        if frame is None:
            boost,z = np.eye(4),event.z if second else 1.
        else:
            pair,boost,z=frame(event,second)
        t,probe = event.E**2,tensor
    f,h = (event.labels[i] for i in slots)
    left,right = ch.species64(f),ch.species64(h)
    axes = lep.Axes(z,rotate)
    B = np.array([pair[0][0][0].T.conj()@ww.matrix(axis)@pair[1][0][0]
                  for axis in axes.vectors])*ww.gw
    def proper(name):
        return ch.two_fermions(probe,"W",sqrt(abs(t)),name,left,left,pair,axes.vectors,right)
    V = proper("Z")
    Q = np.zeros_like(V)
    colored = ch.colors[f]==3
    if left[0] and right[0]:
        A = proper("A")
        V += A+proper("h")
        if colored:
            Q = A*CF*g*g/(ww.e**2*left[1]*right[1])
    for name in ("A","Z","h"):
        for X,Y in (("W",name),(name,"W")):
            V += s.full.exchange.triangle_bosons(tensor,t,left,right,pair,axes,X,Y)
    _,ct = ch.common(scale)
    de = ct["de_over_e"]-ct["ds_over_s"]+(weak.residue(f,scale,False)+weak.residue(h,scale,False))/2
    V += ch.ct_array(de)[:,None,None,None]*B
    if colored:
        dg = (weak.residue(f,scale,True)+weak.residue(h,scale,True))/2
        Q += ch.ct_array(dg)[:,None,None,None]*B
    def global_frame(current):
        X = np.einsum("ij,...jab->...iab",boost.T@axes.vectors.T,current)
        return X if second else X.swapaxes(-1,-2)
    return tuple(map(global_frame,(B,V,Q)))


@lru_cache(None)
def w_propagator(energy,t,t_channel,scale):
    if t_channel:
        return s.full.exchange.propagator(t,scale)
    return lep.propagator(energy,scale)


def w_exchange(tensor,event,t_channel,box,scale,rotate,frame=None):
    X,Xe,Xg = w_vertex(tensor,event,t_channel,False,scale,rotate,frame)
    Y,Ye,Yg = w_vertex(tensor,event,t_channel,True,scale,rotate,frame)
    t = event.t if t_channel else event.E**2
    P = event.P if t_channel else np.array([event.E,0.,0.,0.])

    def split(A,B):
        bare = np.einsum("...aij,...akl,a->...ijkl",A,B,ww.metric)
        L = np.einsum("...aij,...bkl,a,b->...ijkl",A,B,P,P)/t
        return bare-L,L
    def tree(T,L):
        return T/(t-ww.w)-L/ww.w

    T,L = split(X,Y)
    born = tree(T,L)
    B = np.zeros((2,2,*born.shape),complex)
    B[0,0] = born
    V = np.copy(box)
    V[0,0] += tree(*split(Xe,Y))+tree(*split(X,Ye))
    V[1,0] += tree(*split(Xg,Y))+tree(*split(X,Yg))
    dT,dL = w_propagator(event.E,t,t_channel,scale)
    V[0,0] -= dT[:,None,None,None,None]*T/(t-ww.w)**2+dL[:,None,None,None,None]*L/ww.w**2
    return B,V


def neutral_t(tensor,event,box,scale,rotate,transfer=None):
    def vertex(anti):
        if transfer is None:
            pair,boost,z = breit(event,anti)
            field = event.beam
        else:
            field,pair,boost,z = transfer(event,anti)
        basis = ch.b.axes(z,rotate)
        tensor_t = spacelike(tensor,event.t)
        ext = ch.species64(field)
        mate = ch.species64(ch.partners[field])
        size = sqrt(-event.t)
        m,Q,_ = ext
        row,col = (state for state,_ in pair)
        # Local shifts applied to the separate left and right spinors.
        dm,L,R = ch.external(field,scale)
        a,b = ch.massless_shifts(ch.species[field][0],(ew.e*ch.species[field][1])**2,scale)
        dm,L,R = dm+a,L+b,R+b
        scalar = dm+(L+R)/2
        B = np.zeros((3,4,2,2),complex)
        D = np.zeros((3,*B.shape),complex)
        for i,parent in enumerate(("A","Z","h")):
            first,last = (scalar,scalar) if parent=="h" else (L,R)
            U,V = (ch.ct_array(d)[:,None,None] for d in (first,last))
            for j,_ in ref.polarizations(parent):
                x,y = ref.vertex(parent,j,m,*ext)(*col)
                first,last = row[0].T.conj()@x,row[1].T.conj()@y
                B[i,j] = first+last
                D[:,i,j] = U*first+V*last
        X = B[0]*g/(ww.e*Q)
        G = D[:,0]*g/(ww.e*Q)
        def unrotate(current):
            return np.einsum("ij,...ajkl->...aikl",basis.T,current)
        V = unrotate(s.full.two_bosons(tensor_t,size,ext,mate,pair,basis))
        for name in ("A","Z","W","h"):
            inner = mate if name=="W" else ext
            h = unrotate(s.full.two_fermions(tensor_t,size,name,ext,inner,pair,basis))
            V += h
            G += h[:,0]*g/(ww.e*inner[1])
            if name=="A":
                photon = h
        mass,shift = ch.massless_shifts(ch.species[field][0],CF*ch.inputs["GG"]**2,scale)
        Z = ch.ct_array(shift)
        induced = CF*(g/(ww.e*Q))**2*photon+Z[:,None,None,None,None]*B
        induced[:,2] += ch.ct_array(mass)[:,None,None,None]*B[2]
        loop = (CF-CA/2)*(g/(ww.e*Q))**3*photon[:,0]+Z[:,None,None,None]*X
        loop += s.adjoint(tensor_t,ext,pair,basis,-event.t,X/g)
        def vector(current):
            return np.einsum("ij,...jab->...iab",boost.T,current)
        for h in (B,V,D,induced):
            h[...,:2,:,:,:] = vector(h[...,:2,:,:,:])
        values = B,V,D,vector(X),vector(G),induced,vector(loop)
        return values if anti else tuple(u.swapaxes(-1,-2) for u in values)

    A,U,D,X,Xe,Ag,Xg = vertex(False)
    B,V,F,Y,Ye,Bg,Yg = vertex(True)
    t,P = event.t,event.P
    def L(x,y):
        return np.einsum("a,...aij,b,...bkl->...ijkl",P,x,P,y)/t
    def T(x,y):
        return np.einsum("a,...aij,...akl->...ijkl",ww.metric,x,y)-L(x,y)
    def tree(x,y):
        ax,zx,hx = (x[...,i,:,:,:] for i in range(3))
        ay,zy,hy = (y[...,i,:,:,:] for i in range(3))
        scalar = np.einsum("...ij,...kl->...ijkl",hx[...,0,:,:],hy[...,0,:,:])
        terms = (T(ax,ay)/t,T(zx,zy)/(t-ww.z),(T(ax,zy)+T(zx,ay))/(t-ww.z),
                 -L(zx,zy)/ww.z,-scalar/(t-ww.h))
        return terms[0]+terms[1]+terms[3]+terms[4],np.stack(terms)
    W = np.copy(box)
    born,terms = tree(A,B)
    gluon = T(X,Y)/t
    H = np.zeros((2,2,*born.shape),complex)
    H[0,0],H[1,1] = born,gluon
    W[0,0] += np.einsum("avn,vijkl->nijkl",elastic.insertions(t,scale),terms)
    W[0,0] += tree(U+D,B)[0]+tree(A,V+F)[0]
    W[1,0] += tree(Ag,B)[0]+tree(A,Bg)[0]
    W[1,1] += (T(Xe,Y)+T(X,Ye))/t
    W[2,1] += (T(Xg,Y)+T(X,Yg))/t+s.propagator(t,scale)[:,None,None,None,None]*gluon
    return H,W


def soft(event,B):
    p = event.p
    q = [f[1]*w for f,w in zip(event.ext,(-1,1,1,-1))]
    if abs(sum(q))>1.e-14:
        raise ValueError("Charge violation")
    color = {(0,1):np.diag([-CF,CA/2-CF]),(0,2):-np.stack([s.octet,s.direct],axis=1),
             (0,3):np.stack([s.octet,s.crossed],axis=1)}
    a,b = -sum(x*x for x in q),-4*CF*np.eye(2)
    for i,j in combinations(range(4),2):
        r = ww.dot(p[i],p[j])/(event.ext[i][0]*event.ext[j][0])
        cusp = (acosh(r)-(1j*pi if i//2==j//2 else 0))/sqrt(1-1/r**2)
        a -= 2*q[i]*q[j]*cusp
        b = b-2*cusp*color[0,i^j]
    expected = np.zeros((3,*B.shape[1:]),complex)
    expected[:2] = ww.C*ww.e**2*a*B
    expected[1:] += ww.C*g*g*np.einsum("jk,sk...->sj...",b,B)
    return expected


def interference(B,V):
    out = np.zeros(4,complex)
    for i,T in enumerate(B):
        for j,U in enumerate(V):
            out[i+j] += np.sum(T[0].conj()*U[0])/2+np.sum(T[1].conj()*U[1])/9
    return out


def generate(folder,destination,group):
    rows,checks,previous = [],[],{}
    for scale in (1,2):
        _,tensor = s.full.exchange.integrals(folder/"ew-weak-lower-reference.so",scale)
        cases = []
        for (i,j),(E,x) in product(families[group],s.full.grid):
            r = Event(group,i,j,E,x)
            def routing(reversed):
                if group=="charged":
                    return boxes(tensor,r,False,True,reversed),0.
                return s.boxes(tensor,i,j,E,x,reversed),boxes(tensor,r,True,group=="partners",reversed)
            first,second = routing(False),routing(True)
            cases.append((r,*first,max(np.max(abs(a-b)) for a,b in zip(first,second))))
        library = folder/"ew-ww-current-reference.so"
        tensor = ww.tensors(library)
        if scale!=1:
            lib = ct.CDLL(str(library.resolve()))
            lib.start.argtypes = [ct.c_double]
            lib.start.restype = ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ArithmeticError("Expected binary128 COLLIER")
        for event,direct,crossed,reroute in cases:
            i,j,E,x = event.beam,event.field,event.E,event.z

            def independent(rotate):
                if group=="elastic":
                    return neutral_t(tensor,event,crossed,scale,rotate)
                if group=="partners":
                    return w_exchange(tensor,event,True,crossed,scale,rotate)
                return w_exchange(tensor,event,False,direct,scale,rotate)
            B,V = independent(False)
            rotate = max(abs(a-b).max() for a,b in zip((B,V),independent(True)))
            if group!="charged":
                A = s.current(tensor,i,0,E,1.,scale)
                Y = s.current(tensor,j,1,E,x,scale)
                H,W = s.amplitude(A,Y,direct,E,scale)
                B = -np.einsum("ij,kj...->ki...",cross,B.swapaxes(-3,-2))
                B[0,0] += H[0]
                B[1,1] += H[1]
                V = W-np.einsum("ij,kj...->ki...",cross,V.swapaxes(-3,-2))
            uv,finite,ir = V.transpose(2,0,1,3,4,5,6)
            norm = np.linalg.norm(B)
            if not norm or not np.isfinite(B).all() or not np.isfinite(V).all():
                raise ArithmeticError("Invalid amplitude")
            expected = soft(event,B)
            slope = ir.copy()
            slope[2] += ww.C*g*g*s.beta*B[1]
            key = i,j,E
            delta = np.zeros((3,2)) if scale==1 else np.max(abs(finite-previous[key]-log(4)*slope),axis=(2,3,4,5))
            previous[key] = finite
            errors = np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-expected).max(),
                               delta.max(),reroute,rotate])/norm
            checks.append(errors)
            print(group,i,j,E,scale,"B",*B[:,:,0,1,0,1].ravel(),"Vavg",*interference(B,finite),
                  "errors",*errors,flush=True)
            if max(errors)>1.e-10:
                print("uv",abs(uv).max(axis=(2,3,4,5)),"ir",abs(ir-expected).max(axis=(2,3,4,5)),
                      "slope",delta,flush=True)
            for idx in np.ndindex(B.shape[2:]):
                base = [i,j,E,x,scale*sqrt(ww.z),*(2*k-1 for k in idx)]
                for k,c in product(range(3),range(2)):
                    tree = B[(slice(None),c,*idx)]
                    p,v = ir[(k,c,*idx)],finite[(k,c,*idx)]
                    rows.append([*base,s.names[k],(1,8)[c],*tree.real,p.real,p.imag,v.real,v.imag])
    worst = np.max(checks,axis=0)
    print(len(rows),"signed coefficients. Max phase, UV, soft, scale, rerouting, rotation / tree norm",*worst)
    if len(rows)!=384*len(families[group]) or not np.isfinite(worst).all() or max(worst)>1.e-10:
        raise ArithmeticError("Failed virtual controls")
    labels = "beam field energy cosine mu h1 h2 h3 h4 sector color born_ew born_gg ir_re ir_im re im"
    with (destination/(group+".csv")).open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(labels.split())
        writer.writerows(rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("group",choices=(*families,"all"),default="all",nargs="?")
    args = parser.parse_args()
    for gname in (families if args.group=="all" else [args.group]):
        generate(args.folder,args.output,gname)
