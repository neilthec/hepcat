"""Independent charged exchange at timelike and spacelike transfer."""
from itertools import product
from pathlib import Path
from types import SimpleNamespace
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'checks/leptonic-current-reference'))
import leptons as reference

ch,lower,ww=reference.ch,reference.lower,reference.ww


def timelike(r):
    return (reference.States(r.field.lower(),r.energy,1.),
            reference.States(r.field.lower(),r.energy,r.cosine))


def charged_boxes(tensor,r,reverse):
    if r.anti:
        return reference.boxes(tensor,*timelike(r),r.energy,reverse)
    # Two incoming particles. The second row is the scattered neutrino.
    # Keep positive-energy endpoints in the longitudinal contractions
    # while crossing the momentum of each massive leg in the integral.
    nu_in,f_out,nu_out,f_in=r.states
    m=r.m
    a=m*m
    transfer=r.p1+r.p2
    result=np.zeros((3,2,2,2,2),complex)

    def spins(name):
        return list(enumerate(ww.metric)) if name=="A" else lower.polarizations(name)

    paths=[("W",N,True,m,m) for N in ("A","Z","h")]
    paths+=[("W","Z",False,m,0.),("Z","W",True,0.,0.),("Z","W",False,0.,m)]
    for X,Y,near,mi,mf in paths:
        target,sign=(r.p3,1) if near else (r.p4,-1)
        x,y=ch.v.mass[X],ch.v.mass[Y]
        first,last=0.,a
        c,d=(a,0.) if near else (0.,a)
        p,q,flow=r.p1,target,-1
        if reverse:
            p,q,flow=-r.p2,target-transfer,1
            first,last,c,d=last,first,d,c
            x,y=y,x
        ri,rf=flow*p,flow*q
        moments=[
            tensor([-transfer,rf],[r.s,c,d],[x,y,mf]),
            tensor([-transfer,ri],[r.s,last,first],[x,y,mi]),
            tensor([-transfer],[r.s],[x,y]),
            tensor([ri,-transfer,rf],[first,last,c,d,r.s,r.t if near else r.u],[x,mi,y,mf])]
        for (i,u),(j,v) in product(spins(X),spins(Y)):
            U,V=((X,i),(Y,j)) if near else ((Y,j),(X,i))
            tail=lower.endpoint((X,i),nu_in,r.p1,-1,0.,mi,0.,0.,.5)
            head=lower.endpoint((Y,j),f_out,-r.p2,-1,m,m,mi,-1.,-.5)
            row=lower.endpoint(U,nu_out,r.p3,-1,0.,0.,mf,0.,.5)
            col=lower.endpoint(V,f_in,-r.p4,-1,m,mf,m,-1.,-.5)
            if j=='q':
                head*=-1
            if V[1]=='q':
                col*=-1
            hi,qi=lower.shifted(lower.divide(head,tail,mi),p,flow)
            hf,qf=lower.shifted(lower.divide(row,col,mf),sign*q,sign*flow)
            for I,(L,R) in zip(moments,((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                result+=u*v*np.einsum("aji,vab,bkl->vijkl",L,I,R)
    return ww.C*result


def charged_amplitude(tensor,r,scale,box,rotate):
    if r.anti:
        first,last=timelike(r)
        upper=reference.vertex(tensor,first,True,r.energy,scale,rotate)
        lower=reference.vertex(tensor,last,False,r.energy,scale,rotate)
        return reference.amplitude(upper,lower,box,r.energy,scale)
    nu_in,f_out,nu_out,f_in=r.states
    event=SimpleNamespace(beam=r.beam,field=r.field,scale=scale,t=r.s,P=r.p1+r.p2,
                          initial=nu_in,anti=nu_out,out=f_out,antiout=f_in,
                          p1=r.p1,p2=-r.p3,p3=-r.p2,p4=r.p4)
    # charged_exchange verifies the spacelike current with a second
    # transverse basis internally. Its two row labels are interleaved.
    B,V=reference.ex.charged_exchange(tensor,event,box.swapaxes(-2,-3))
    return B.swapaxes(-2,-3),V.swapaxes(-2,-3)
