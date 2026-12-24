#!/usr/bin/env python3
"""Signed Feynman validation of spacelike massive charged currents.

Use independent Feynman rules and binary128 COLLIER only in this test.
The two transfer channels are evaluated at their own physical momenta.
"""
import argparse
import csv
import ctypes as ct
from itertools import product
from math import acosh, log, pi, sqrt, tanh
from pathlib import Path
from types import SimpleNamespace
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'checks/elastic-pair-reference'))
import elastic

ch,ref,ww,ew=elastic.ch,elastic.ref,elastic.ww,elastic.ew
full,lower=elastic.full,elastic.lower
direct=full.exchange.direct


sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'charged-fks'))
from charged_channels import channels


class Event:
    def __init__(self,beam,field,E,z):
        self.beam,self.field,self.energy,self.cosine=beam,field,E,z
        self.ext=ch.species64(field.lower())
        self.inc=ch.species64(beam.lower())
        self.reverse_i=beam.isupper()
        self.reverse_f=field.islower()
        m,n=self.inc[0],self.ext[0]
        a=self.initial_E=E/2+(m*m-n*n)/(2*E)
        b=E-a
        k=self.k=sqrt((a-m)*(a+m))
        self.t=-2*k*k*(1-z)
        self.s=E*E
        self.u=2*(m*m+n*n)-self.s-self.t
        if self.reverse_i!=self.reverse_f:
            self.s,self.u=self.u,self.s
        self.p1=np.array([a,0.,0.,k])
        self.p3=np.array([a,k*sqrt(1-z*z),0.,k*z])
        self.P=self.p1-self.p3
        total=np.array([E,0.,0.,0.])
        self.p2,self.p4=total-self.p1,total-self.p3
        J=np.array([[0.,-1.],[1.,0.]])
        def states(energy,mass,anti,reverse):
            first,last=(ref.external(energy,mass,u)[anti] for u in (1.,z))
            if reverse:
                return tuple(J@h for h in last),tuple(J@h for h in first)
            return first,last
        x,y=states(a,m,self.reverse_i,self.reverse_i)
        u,v=states(b,n,not self.reverse_f,self.reverse_f)
        if self.reverse_i:
            self.p1,self.p3=-self.p3,-self.p1
        if self.reverse_f:
            self.p2,self.p4=-self.p4,-self.p2
        self.states=x,u,y,v


def boxes(tensor,r,reverse,project=None):
    """Two independent routes for each of the crossed open polynomials."""
    n,R,J=r.inc
    m,Q,T=r.ext
    a,b=n*n,m*m
    initial,row_state,out,col_state=r.states
    result=np.zeros((3,2,2,2,2),complex)

    def spins(X):
        return list(enumerate(ww.metric)) if X=="A" else lower.polarizations(X)

    for X,Y in [*product(("A","Z","h"),repeat=2),("W","W")]:
        mi,mf=(n,m) if X!="W" else (ch.species64(ch.partners[a.lower()])[0]
                                    for a in (r.beam,r.field))
        for near in ([T*J>0] if X=="W" else [True,False]):
            target,sign=(-r.p2,1) if near else (r.p4,-1)
            x,y=ch.v.mass[X],ch.v.mass[Y]
            if reverse:
                x,y=y,x
            start,end,flow=(r.p1-r.P,target-r.P,1) if reverse else (r.p1,target,-1)
            ri,rf=flow*start,flow*end
            moments=[
                tensor([-r.P,rf],[r.t,b,b],[x,y,mf]),
                tensor([-r.P,ri],[r.t,a,a],[x,y,mi]),
                tensor([-r.P],[r.t],[x,y]),
                tensor([ri,-r.P,rf],[a,a,b,b,r.t,r.s if near else r.u],[x,mi,y,mf])]
            piece=result if project is None else np.zeros_like(result)
            for (i,w),(j,z) in product(spins(X),spins(Y)):
                U,V=((X,i),(Y,j)) if near else ((Y,j),(X,i))
                si=-1 if r.reverse_i else 1
                sf=-1 if r.reverse_f else 1
                tail=lower.endpoint((X,i),initial,si*r.p1,-si,n,mi,n,R,J)
                head=lower.endpoint((Y,j),out,si*r.p3,-si,n,n,mi,R,J)
                row=lower.endpoint(U,row_state,sf*r.p2,sf,m,m,mf,Q,T)
                col=lower.endpoint(V,col_state,sf*r.p4,sf,m,mf,m,Q,T)
                if i=="q":
                    tail*=si
                if j=="q":
                    head*=-si
                if U[1]=="q":
                    row*=-sf
                if V[1]=="q":
                    col*=sf
                hi,qi=lower.shifted(lower.divide(head,tail,mi),start,flow)
                hf,qf=lower.shifted(lower.divide(row,col,mf),sign*end,sign*flow)
                for I,(A,B) in zip(moments,((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                    piece+=w*z*np.einsum("aki,vab,bjl->vijkl",A,I,B)
            if project is not None:
                project(X,Y,near,ww.C*piece)
    return ww.C*result


def currents(tensor,r,scale,second,rotate):
    """Both Weyl currents at spacelike transfer, including the scalar coupling."""
    field=r.field.lower() if second else r.beam.lower()
    ext=ch.species64(field)
    partner=ch.species64(ch.partners[field])
    m,Q,_=ext
    line=SimpleNamespace(**vars(r))
    line.energy=2*(r.energy-r.initial_E if second else r.initial_E)
    line.m=m
    original,pair,boost=elastic.breit(line,second)
    basis=ch.b.axes(-sqrt((1-r.cosine)/2),rotate)
    size=sqrt(-r.t)

    def spacelike(shifts,inv,masses,**kwargs):
        if len(inv)!=3 or not np.isclose(inv[1],-r.t):
            raise ValueError("Unexpected triangle")
        return tensor(shifts,[inv[0],r.t,inv[2]],masses,**kwargs)

    V=full.two_bosons(spacelike,size,ext,partner,pair,basis)
    for name in ("A","Z","h","W"):
        internal=partner if name=="W" else ext
        part=full.two_fermions(spacelike,size,name,ext,internal,pair,basis)
        V+=part
        if name=="A" and ch.colors[field]==3:
            strong=ew.model["GG"]**2*4/3
            V+=part*float(strong/(ew.e*Q)**2)
    V=np.einsum("ij,...ajkl->...aikl",basis.T,V)
    V[:,:2]=np.einsum("ij,...ajkl->...aikl",boost.T,V[:,:2])
    L,R=direct.shifts(field,scale)
    mass=ch.species[field][0]
    dm=ch.external(field,scale)[0]+ch.massless_shifts(mass,(ew.e*Q)**2,scale)[0]
    if second and ch.colors[field]==3:
        change,gluon=ch.massless_shifts(mass,strong,scale)
        dm+=change
        L,R=L+ch.ct_array(gluon),R+ch.ct_array(gluon)
    row,col=(state for state,_ in original)
    B=np.zeros((3,4,2,2),complex)
    C=np.zeros_like(V)
    for i,parent in enumerate(("A","Z","h")):
        for j,_ in ref.polarizations(parent):
            x,y=ref.vertex(parent,j,m,*ext)(*col)
            left,right=row[0].T.conj()@x,row[1].T.conj()@y
            B[i,j]=left+right
            if parent=="h":
                C[:,i,j]=(ch.ct_array(dm)+(L+R)/2)[:,None,None]*B[i,j]
            else:
                C[:,i,j]=L[:,None,None]*left+R[:,None,None]*right
    if not second:
        B,V,C=(a.swapaxes(-1,-2) for a in (B,V,C))
    return B,V,C


def soft(r):
    a,Q,_=r.inc
    b,q,_=r.ext
    A=(r.energy*r.energy-a*a-b*b)/2
    def scale(c,timelike=False):
        u=acosh(c)
        return (u-(1j*pi if timelike else 0))/tanh(u)-1
    def line(m):
        return scale(1-r.t/(2*m*m))
    total=Q*Q*line(a)+q*q*line(b)
    sign=1 if r.reverse_i!=r.reverse_f else -1
    total+=2*sign*Q*q*(scale((A+r.t/2)/(a*b))-scale(A/(a*b),True))
    value=2*float(ew.C*ew.e**2)*total
    if ch.colors[r.field.lower()]==3:
        value+=2*float(ew.C*ew.model["GG"]**2*4/3)*line(b)
    return value


def exchange_states(r):
    """Exchange the external states, then rotate the plane about z."""
    exchanged=Event(r.beam,r.field,r.energy,-r.cosine)
    a,b,c,d=r.states
    if r.reverse_i:
        a,c=c,a
    if r.reverse_f:
        b,d=d,b
    c,d=d,c
    if r.reverse_i:
        a,c=c,a
    if r.reverse_f:
        b,d=d,b
    # The common phase of this spin rotation cancels between
    # two rows and two columns. Keep its relative minus sign.
    axis=np.diag([1.,-1.])
    exchanged.states=tuple(tuple(axis@s for s in state) for state in (a,b,c,d))
    return exchanged


def evaluate(folder,output,probes):
    previous={}
    maximum=0.
    rows=[]
    for scale in (1,2):
        _,moments=full.exchange.integrals(folder/"ew-weak-lower-reference.so",scale)
        cases=[]
        for (n,f),(E,z) in product(probes,full.grid):
            r=Event(n,f,E,z)
            for line in ([r,exchange_states(r)] if n==f else [r]):
                box=boxes(moments,line,False)
                route=abs(box-boxes(moments,line,True)).max()
                cases.append((line,box,route))
        library=folder/"ew-ww-current-reference.so"
        tensor=ww.tensors(library)
        if scale!=1:
            lib=ct.CDLL(str(library.resolve()))
            lib.start.argtypes=[ct.c_double]
            lib.start.restype=ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ArithmeticError("Expected binary128 COLLIER")
        awaiting=None
        for r,box,route in cases:
            def terms(rotate):
                left=currents(tensor,r,scale,False,rotate)
                right=currents(tensor,r,scale,True,rotate)
                return elastic.combine(r,left,right,box,scale)
            base=terms(False)
            rotation=max(abs(a-b).max() for a,b in zip(base,terms(True)))
            def reorder(a):
                if r.reverse_i:
                    a=a.swapaxes(-4,-2)
                if r.reverse_f:
                    a=a.swapaxes(-3,-1)
                return a
            B,proper,local=map(reorder,base)
            if r.beam==r.field:
                if awaiting is None:
                    awaiting=(r,B,proper,local,route,rotation)
                    continue
                r,b,v,c,dr,rot=awaiting
                awaiting=None
                B,proper,local=(x-y.swapaxes(-1,-2)
                                 for x,y in zip((b,v,c),(B,proper,local)))
                route=max(route,dr)
                rotation=max(rotation,rot)
            uv,finite,ir=proper+local
            norm=np.linalg.norm(B)
            if not norm or not np.isfinite([B,uv,finite,ir]).all():
                raise ArithmeticError("Invalid amplitude")
            key=r.beam,r.field,r.energy,r.cosine
            scale_error=0. if scale==1 else abs(finite-previous[key]-log(4)*ir).max()
            previous[key]=finite
            errors=np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-soft(r)*B).max(),
                             scale_error,abs(local.imag).max(),route,rotation])/norm
            maximum=max(maximum,max(errors))
            print(*key,scale,'avg',norm**2/4,np.sum(B*finite)/2,'errors',*errors,flush=True)
            for idx in np.ndindex(B.shape):
                rows.append([*key,scale*sqrt(ww.z),*(2*i-1 for i in idx),
                             B[idx].real,ir[idx].real,ir[idx].imag,finite[idx].real,finite[idx].imag])
    if not np.isfinite(maximum) or maximum>1.e-9:
        raise ArithmeticError(f'Failed signed reference controls {maximum}')
    with output.open('w') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow('beam field energy cosine mu h1 h2 h3 h4 born ir_re ir_im re im'.split())
        w.writerows(rows)
    print('Signed spin states',len(rows),'maximum control residual',maximum)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--pilot',action='store_true')
    parser.add_argument('--slot',type=int,choices=range(14))
    args=parser.parse_args()
    probes=[]
    for index,(n,f,*_) in enumerate(channels()):
        slot=(0 if f.lower() in 'eml' else 4 if f.lower() in 'uct' else 8)+index%4
        if args.slot is None or args.slot==slot:
            probes.append((n,f))
    if args.slot in (12,13):
        labels='eml' if args.slot==12 else 'EML'
        probes=[(f,f) for f in labels]
    evaluate(args.folder,args.output,probes[:1] if args.pilot else probes)
