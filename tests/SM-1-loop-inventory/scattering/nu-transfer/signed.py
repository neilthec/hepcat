#!/usr/bin/env python3
"""Signed Feynman validation of spacelike neutrino and antineutrino currents.

Use independent Feynman rules and binary128 COLLIER only in this test.
The two transfer channels are evaluated at their own physical momenta.
"""
import argparse
import csv
import ctypes as ct
from itertools import product
from math import acosh, log, sqrt, tanh
from pathlib import Path
from types import SimpleNamespace
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'checks/elastic-pair-reference'))
import elastic

ch,ref,ww,ew=elastic.ch,elastic.ref,elastic.ww,elastic.ew
full,lower=elastic.full,elastic.lower
direct=full.exchange.direct


class Event:
    def __init__(self,beam,field,E,z):
        self.beam,self.field,self.energy,self.cosine=beam,field,E,z
        self.ext=ch.species64(field.lower())
        self.anti=field.isupper()
        self.reverse_i=beam[0].isupper()
        self.reverse_f=not self.anti
        m=self.m=self.ext[0]
        k=self.k=(E*E-m*m)/(2*E)
        self.t=-2*k*k*(1-z)
        self.p1=np.array([k,0.,0.,k])
        self.p3=np.array([k,k*sqrt(1-z*z),0.,k*z])
        self.P=self.p1-self.p3
        total=np.array([E,0.,0.,0.])
        p2,p4=total-self.p1,total-self.p3
        J=np.array([[0.,-1.],[1.,0.]])
        # Reverse the neutrino line for an incident antineutrino. Rotate
        # the external antiparticle spinors from -z to +z and reverse the
        # momentum flow, so the outgoing state becomes the column.
        if self.reverse_i:
            a,c=(tuple(J@h for h in ref.external(k,0.,u)[1]) for u in (z,1.))
            self.p1,self.p3=-self.p3,-self.p1
        else:
            a,c=(ref.external(k,0.,u)[0] for u in (1.,z))
        if self.anti:
            b,d=(ref.external(E-k,m,u)[1] for u in (1.,z))
            self.p2,self.p4=p2,p4
            self.s,self.u=E*E,2*m*m-E*E-self.t
        else:
            # The first state on an open line is the row. With a charged
            # particle it is the outgoing state and with an antiparticle
            # it is the incoming state. Reverse the momenta with the row.
            b,d=(tuple(J@h for h in ref.external(E-k,m,u)[0]) for u in (z,1.))
            self.p2,self.p4=-p4,-p2
            self.s,self.u=2*m*m-E*E-self.t,E*E
        if self.reverse_i:
            self.s,self.u=self.u,self.s
        self.states=a,b,c,d


def boxes(tensor,r,reverse):
    """Cross the two charged endpoints and test both loop routings."""
    m,Q,T=r.ext
    d=m*m
    initial,row_state,out,col_state=r.states
    result=np.zeros((3,2,2,2,2),complex)
    for X in ("Z","W"):
        mi,mf=(0.,m) if X=="Z" else (ch.species64(ch.partners[a])[0]
                                    for a in (r.beam.lower(),r.field.lower()))
        for near in ([T>0] if X=="W" else [True,False]):
            target,sign=(-r.p2,1) if near else (r.p4,-1)
            x=ch.v.mass[X]
            start,end,flow=(r.p1-r.P,target-r.P,1) if reverse else (r.p1,target,-1)
            ri,rf=flow*start,flow*end
            moments=[
                tensor([-r.P,rf],[r.t,d,d],[x,x,mf]),
                tensor([-r.P,ri],[r.t,0.,0.],[x,x,mi]),
                tensor([-r.P],[r.t],[x,x]),
                tensor([ri,-r.P,rf],[0.,0.,d,d,r.t,r.s if near else r.u],[x,mi,x,mf])]
            for (i,w),(j,z) in product(lower.polarizations(X),repeat=2):
                U,V=((X,i),(X,j)) if near else ((X,j),(X,i))
                sign_n=-1 if r.reverse_i else 1
                tail=lower.endpoint((X,i),initial,sign_n*r.p1,-sign_n,0.,mi,0.,0.,.5)
                head=lower.endpoint((X,j),out,sign_n*r.p3,-sign_n,0.,0.,mi,0.,.5)
                sign_f=1 if r.anti else -1
                row=lower.endpoint(U,row_state,sign_f*r.p2,sign_f,m,m,mf,Q,T)
                col=lower.endpoint(V,col_state,sign_f*r.p4,sign_f,m,mf,m,Q,T)
                if i=="q":
                    tail*=sign_n
                if j=="q":
                    head*=-sign_n
                if U[1]=="q":
                    row*=-sign_f
                if V[1]=="q":
                    col*=sign_f
                hi,qi=lower.shifted(lower.divide(head,tail,mi),start,flow)
                hf,qf=lower.shifted(lower.divide(row,col,mf),sign*end,sign*flow)
                for I,(A,B) in zip(moments,((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                    result+=w*z*np.einsum("aki,vab,bjl->vijkl",A,I,B)
    return ww.C*result


def currents(tensor,r,scale,charged,rotate):
    """Both Weyl currents at spacelike transfer, including the induced photon."""
    field=r.field.lower() if charged else r.beam.lower()
    ext=ch.species64(field)
    partner=ch.species64(ch.partners[field])
    m,Q,_=ext
    line=SimpleNamespace(**vars(r))
    line.energy=2*(r.energy-r.k if charged else r.k)
    line.m=m
    original,pair,boost=elastic.breit(line,charged)
    basis=ch.b.axes(-sqrt((1-r.cosine)/2),rotate)
    size=sqrt(-r.t)

    def spacelike(shifts,inv,masses,**kwargs):
        if len(inv)!=3 or not np.isclose(inv[1],-r.t):
            raise ValueError("Unexpected triangle")
        return tensor(shifts,[inv[0],r.t,inv[2]],masses,**kwargs)

    V=full.two_bosons(spacelike,size,ext,partner,pair,basis)
    for name in (("A","Z","h","W") if charged else ("Z","W")):
        internal=partner if name=="W" else ext
        part=full.two_fermions(spacelike,size,name,ext,internal,pair,basis)
        V+=part
        if name=="A" and ch.colors[field]==3:
            strong=ew.model["GG"]**2*4/3
            V+=part*float(strong/(ew.e*Q)**2)
    V=np.einsum("ij,...ajkl->...aikl",basis.T,V)
    V[:,:2]=np.einsum("ij,...ajkl->...aikl",boost.T,V[:,:2])
    L,R=direct.shifts(field,scale)
    if charged and ch.colors[field]==3:
        _,gluon=ch.massless_shifts(ch.species[field][0],strong,scale)
        L,R=L+ch.ct_array(gluon),R+ch.ct_array(gluon)
    row,col=(state for state,_ in original)
    B=np.zeros((3,4,2,2),complex)
    C=np.zeros_like(V)
    for i,parent in enumerate(("A","Z")):
        for j in range(4):
            x,y=ref.vertex(parent,j,m,*ext)(*col)
            left,right=row[0].T.conj()@x,row[1].T.conj()@y
            B[i,j]=left+right
            C[:,i,j]=L[:,None,None]*left+R[:,None,None]*right
    # The external neutrino has no scalar coupling.
    V[:,2]=0.
    if not charged:
        B,V,C=(a.swapaxes(-1,-2) for a in (B,V,C))
    return B,V,C


def evaluate(folder,output,probes,partners=False):
    if partners:
        import partner
    previous={}
    maximum=0.
    rows=[]
    for scale in (1,2):
        _,moments=full.exchange.integrals(folder/"ew-weak-lower-reference.so",scale)
        cases=[]
        for (n,f),(E,z) in product(probes,full.grid):
            r=Event(n,f,E,z)
            box=boxes(moments,r,False)
            route=abs(box-boxes(moments,r,True)).max()
            other=None
            if partners:
                other=partner.charged_boxes(moments,r,False)
                route=max(route,abs(other-partner.charged_boxes(moments,r,True)).max())
            cases.append((r,box,route,other))
        library=folder/"ew-ww-current-reference.so"
        tensor=ww.tensors(library)
        if scale!=1:
            lib=ct.CDLL(str(library.resolve()))
            lib.start.argtypes=[ct.c_double]
            lib.start.restype=ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ArithmeticError("Expected binary128 COLLIER")
        for r,box,route,other in cases:
            def terms(rotate):
                left=currents(tensor,r,scale,False,rotate)
                right=currents(tensor,r,scale,True,rotate)
                neutral=elastic.combine(r,left,right,box,scale)
                if partners:
                    born,correction=partner.charged_amplitude(tensor,r,scale,other,rotate)
                    B,V,C=neutral
                    return B-born,V-correction,C
                return neutral
            base=terms(False)
            rotation=max(abs(a-b).max() for a,b in zip(base,terms(True)))
            def physical(a):
                if r.reverse_i:
                    a=a.swapaxes(-4,-2)
                if r.reverse_f:
                    a=a.swapaxes(-3,-1)
                return a
            B,proper,local=map(physical,base)
            uv,finite,ir=proper+local
            norm=np.linalg.norm(B)
            if not norm or not np.isfinite([B,uv,finite,ir]).all():
                raise ArithmeticError("Invalid amplitude")
            key=r.beam,r.field,r.energy,r.cosine
            m,Q,_=r.ext
            strength=(ew.e*Q)**2
            if ch.colors[r.field.lower()]==3:
                strength+=ew.model["GG"]**2*4/3
            chi=acosh(1-r.t/(2*m*m))
            soft=2*float(ew.C*strength)*(chi/tanh(chi)-1)
            scale_error=0. if scale==1 else abs(finite-previous[key]-log(4)*ir).max()
            previous[key]=finite
            errors=np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-soft*B).max(),
                             scale_error,abs(local.imag).max(),route,rotation])/norm
            maximum=max(maximum,max(errors))
            print(*key,scale,'avg',norm**2/2,np.sum(B*finite),'errors',*errors,flush=True)
            for h2,h4 in product(range(2),repeat=2):
                h=int(r.reverse_i)
                idx=h,h2,h,h4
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
    parser.add_argument('--partners',action='store_true')
    args=parser.parse_args()
    probes=[('ne','M'),('ne','m')] if args.pilot else [(n,f) for n,f in product(
        ('ne','nm','nl'),'emludcsbtEMLUDCSBT') if 'n'+f.lower()!=n]
    if args.partners:
        probes=[('n'+f,g) for f in 'eml' for g in (f,f.upper())]
    probes+=[(n.capitalize(),f) for n,f in probes]
    evaluate(args.folder,args.output,probes,args.partners)
