#!/usr/bin/env python3
"""Crossed Feynman checks for massive quark transfer between generations."""
import argparse
import csv
import ctypes as ct
from itertools import combinations, product
from math import acosh,log,pi,sqrt
from pathlib import Path
from types import SimpleNamespace
import sys

import numpy as np
from channels import TASKS, channels

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/"checks/quark-pair-reference"))
import crossings as cr
from crossings import CF,CA,g,s,ww,ch,elastic,interference
sys.path.insert(0,str(HERE.parent/"charged-transfer"))
import signed as lepton


def boxes(tensor,r,reverse):
    """Preserve both orderings of the two fundamental color generators."""
    terms=np.zeros((3,2,3,2,2,2,2),complex)
    convert=g*g/(ww.e**2*r.inc[1]*r.ext[1])
    def add(X,Y,near,piece):
        value=piece.swapaxes(-3,-2)
        terms[0,0]+=value
        photons=(X=="A")+(Y=="A")
        if photons:
            terms[1,1]+=photons*convert*value
        if photons==2:
            for k,w in enumerate(s.direct if near else s.crossed):
                terms[2,k]+=w*convert**2*value
    lepton.boxes(tensor,r,reverse,add)
    return terms


def transfer(r,second):
    field=r.field.lower() if second else r.beam.lower()
    line=SimpleNamespace(**vars(r))
    line.energy=2*(r.energy-r.initial_E if second else r.initial_E)
    line.m=ch.species64(field)[0]
    _,pair,boost=elastic.breit(line,second)
    return field,pair,boost,-sqrt((1-r.cosine)/2)


def charged(r):
    """Keep the two charged endpoints in the fundamental current order."""
    a,b=r.beam.lower(),r.field.lower()
    if ch.partners[a]!=b:
        return None
    if r.s>0:
        p=(r.p1,r.p2,r.p3,r.p4)
        spin=r.states
        labels=a,b,a,b
    else:
        p=(r.p1,-r.p3,-r.p2,r.p4)
        x,u,y,v=r.states
        spin=x,y,u,v
        labels=a,a,b,b
    return SimpleNamespace(spin=spin,p=p,labels=labels,ext=tuple(map(ch.species64,labels)),
                           P=r.p1+r.p2,E=r.energy,z=r.cosine,t=r.s,
                           reversed=r.reverse_i)


def frame(event,second):
    """Align the two unequal-mass endpoints before taking tensor moments."""
    if event.t>0:
        slots=(2,3) if second else (1,0)
        pair=[(event.spin[i],event.p[i]*(1 if i%2==0 else -1)) for i in slots]
        return pair,np.eye(4),event.z if second!=event.reversed else 1.
    p,q=([-event.p[1],-event.p[3]] if second else [event.p[2],event.p[0]])
    pair=list(zip((event.spin[i] for i in ((1,3) if second else (2,0))),(p,q)))

    def boost(pair,velocity):
        c=1/sqrt(1-np.dot(velocity,velocity))
        B=np.eye(4)
        B[0,0]=c
        B[0,1:]=B[1:,0]=-c*velocity
        B[1:,1:]+=c*c/(1+c)*np.outer(velocity,velocity)
        H=sqrt((c+1)/2)
        K=c/(2*H)*np.einsum("i,ijk->jk",velocity,cr.ref.sigma[1:])
        transformed=[(((H*np.eye(2)+K)@x,(H*np.eye(2)-K)@y),B@v)
                     for (x,y),v in pair]
        return transformed,B

    # Nonzero energy transfer for unequal masses requires a boost along
    # the transfer first. Remove the common transverse motion second.
    k=event.P
    d=np.linalg.norm(k[1:])
    axis=k[1:]/d
    pair,B1=boost(pair,axis*(k[0]/d))
    p=pair[0][1]
    v=p[1:]/p[0]
    pair,B2=boost(pair,v-axis*np.dot(v,axis))
    z=axis[2] if axis[0]>=0 else -axis[2]
    return pair,B2@B1,z


def soft(event,B):
    """Color dipoles in the directed fundamental basis, with physical cuts."""
    mass_a,Q,_=event.inc
    mass_b,R,_=event.ext
    order=[0,2,1,3]
    if event.reverse_i:
        order[0],order[2]=order[2],order[0]
        Q=-Q
    if event.reverse_f:
        order[1],order[3]=order[3],order[1]
        R=-R
    p=[k*(1 if k[0]>0 else -1) for k in (event.p1,event.p2,event.p3,event.p4)]
    if event.reverse_i:
        p[0],p[2]=p[2],p[0]
    if event.reverse_f:
        p[1],p[3]=p[3],p[1]
    q=[-Q,R,Q,-R]
    mass=[mass_a,mass_b]*2
    color = {(0,1):np.diag([-CF,CA/2-CF]),(0,2):-np.stack([s.octet,s.direct],axis=1),
             (0,3):np.stack([s.octet,s.crossed],axis=1)}
    a,b = -sum(x*x for x in q),-4*CF*np.eye(2)
    for i,j in combinations(range(4),2):
        r = ww.dot(p[i],p[j])/(mass[i]*mass[j])
        cusp = (acosh(r)-(1j*pi if i//2==j//2 else 0))/sqrt(1-1/r**2)
        a -= 2*q[i]*q[j]*cusp
        b = b-2*cusp*color[0,order[i]^order[j]]
    expected = np.zeros((3,*B.shape[1:]),complex)
    expected[:2] = ww.C*ww.e**2*a*B
    expected[1:] += ww.C*g*g*np.einsum("jk,sk...->sj...",b,B)
    return expected


def generate(folder,destination,probes):
    rows,checks,previous = [],[],{}
    for scale in (1,2):
        _,tensor = s.full.exchange.integrals(folder/"ew-weak-lower-reference.so",scale)
        cases = []
        for (i,j),(E,x) in product(probes,s.full.grid):
            r=lepton.Event(i,j,E,x)
            w=charged(r)
            swapped=lepton.exchange_states(r) if i==j else None
            def routes(reverse):
                primary=boxes(tensor,r,reverse)
                other=(cr.boxes(tensor,w,w.t<0,True,reverse) if w is not None else
                       boxes(tensor,swapped,reverse) if swapped is not None else 0.)
                return primary,other
            primary,rerouted=routes(False),routes(True)
            error=max(np.max(abs(a-b)) for a,b in zip(primary,rerouted))
            cases.append((r,w,swapped,*primary,error))
        library = folder/"ew-ww-current-reference.so"
        tensor = ww.tensors(library)
        if scale!=1:
            lib = ct.CDLL(str(library.resolve()))
            lib.start.argtypes = [ct.c_double]
            lib.start.restype = ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ArithmeticError("Expected binary128 COLLIER")
        for event,w,swapped,box,other,reroute in cases:
            i,j,E,x=event.beam,event.field,event.energy,event.cosine

            def reorder(value):
                if event.reverse_i:
                    value=value.swapaxes(-4,-2)
                if event.reverse_f:
                    value=value.swapaxes(-3,-1)
                return value
            def independent(rotate):
                primary=cr.neutral_t(tensor,event,box,scale,rotate,transfer)
                result=[reorder(v.swapaxes(-3,-2)) for v in primary]
                if swapped is not None:
                    extra=cr.neutral_t(tensor,swapped,other,scale,rotate,transfer)
                    extra=[reorder(v.swapaxes(-3,-2)).swapaxes(-2,-1) for v in extra]
                elif w is not None:
                    extra=[reorder(v) for v in cr.w_exchange(tensor,w,w.t<0,other,scale,rotate,frame)]
                else:
                    return result
                return [a-np.einsum('ij,kj...->ki...',cr.cross,b)
                        for a,b in zip(result,extra)]
            B,V=independent(False)
            rotate=max(abs(a-b).max() for a,b in zip((B,V),independent(True)))
            uv,finite,ir = V.transpose(2,0,1,3,4,5,6)
            norm = np.linalg.norm(B)
            if not norm or not np.isfinite(B).all() or not np.isfinite(V).all():
                raise ArithmeticError("Invalid amplitude")
            expected = soft(event,B)
            slope = ir.copy()
            slope[2] += ww.C*g*g*s.beta*B[1]
            key = i,j,E,x
            delta = np.zeros((3,2)) if scale==1 else np.max(abs(finite-previous[key]-log(4)*slope),axis=(2,3,4,5))
            previous[key] = finite
            errors = np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-expected).max(),
                               delta.max(),reroute,rotate])/norm
            checks.append(errors)
            print(i,j,E,scale,"B",*B[:,:,0,1,0,1].ravel(),"Vavg",*interference(B,finite),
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
    if len(rows)!=384*len(probes) or not np.isfinite(worst).all() or max(worst)>1.e-10:
        raise ArithmeticError("Failed virtual controls")
    labels = "beam field energy cosine mu h1 h2 h3 h4 sector color born_ew born_gg ir_re ir_im re im"
    with destination.open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(labels.split())
        writer.writerows(rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--slot",type=int,choices=range(len(TASKS)))
    parser.add_argument("--pilot",action="store_true")
    args=parser.parse_args()
    indices=range(16) if args.slot is None else [args.slot]
    probes=[pair for i in indices for pair in channels(i)]
    generate(args.folder,args.output,probes[:1] if args.pilot else probes)
