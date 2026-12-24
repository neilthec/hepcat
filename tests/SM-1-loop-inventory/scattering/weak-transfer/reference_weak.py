#!/usr/bin/env python3
"""Independent signed charged-current transfer with massive W endpoints."""
import argparse
import csv
import ctypes as ct
from itertools import combinations, product
from math import acosh,log,pi,sqrt
from pathlib import Path
import sys
from importlib.util import module_from_spec,spec_from_file_location
import numpy as np
from beams import TASKS,group,spins

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'quark-transfer'))
spec=spec_from_file_location('elastic_reference',Path(sys.path[0])/'reference.py')
elastic=module_from_spec(spec)
spec.loader.exec_module(elastic)
cr,s,ww,ch,CF,g=elastic.cr,elastic.s,elastic.ww,elastic.ch,elastic.CF,elastic.g


class Event:
    def __init__(self,legs,E,z):
        self.legs,self.E,self.z=legs,E,z
        self.physical=tuple(ch.species64(x.lower()) for x in legs)
        m,n,f,h=[u[0] for u in self.physical]
        a,b=(E/2+(r*r-t*t)/(2*E) for r,t in ((m,n),(f,h)))
        p,q=sqrt((a-m)*(a+m)),sqrt((b-f)*(b+f))
        x=np.array([a,0.,0.,p])
        y=np.array([b,q*sqrt(1-z*z),0.,q*z])
        total=np.array([E,0.,0.,0.])
        self.q=x,total-x,y,total-y
        self.sgn=tuple(-1 if f[0].isupper() else 1 for f in legs)
        self.index=[0,1,2,3]
        turn=np.array([[0.,-1.],[1.,0.]])
        def state(i):
            anti=self.sgn[i]<0
            spin=cr.ref.external(self.q[i][0],self.physical[i][0],z if i>1 else 1.)[anti]
            if bool(i%2)!=anti:
                self.index[i]=i^2
                return tuple(turn@u for u in spin)
            return spin
        external=tuple(map(state,range(4)))
        self.spin=tuple(external[i] for i in self.index)
        # The second pair starts with the row, so its momentum runs
        # opposite the directed momentum of the first (column) pair.
        self.p=tuple((-1)**i*self.sgn[i]*self.q[i] for i in self.index)
        self.labels=tuple(legs[i].lower() for i in self.index)
        self.ext=tuple(self.physical[i] for i in self.index)
        self.P=self.p[0]-self.p[2]
        self.t=m*m+f*f-2*(a*b-p*q*z)
        if self.t>=0:
            raise ValueError('Expected spacelike transfer')

    def reorder(self,a):
        a=a.swapaxes(-2,-3)
        if self.index[0]!=0:
            a=a.swapaxes(-4,-2)
        if self.index[1]!=1:
            a=a.swapaxes(-3,-1)
        return a


def soft(event,B):
    """Independent massive dipole action on a pure singlet W exchange."""
    q=[f[1]*event.sgn[i]*(-1 if i<2 else 1) for i,f in enumerate(event.physical)]
    if abs(sum(q))>1.e-12:
        raise ValueError('Nonconserving charged sector')
    m=[x[0] for x in event.physical]
    colored=[ch.colors[t.lower()]==3 for t in event.legs]
    a=b=0
    for i,j in combinations(range(4),2):
        if m[i] and m[j]:
            z=ww.dot(event.q[i],event.q[j])/(m[i]*m[j])
            cusp=(acosh(z)-(1j*pi if i//2==j//2 else 0))/sqrt(1-1/z**2)-1
            a-=q[i]*q[j]*cusp
            if colored[i] and j-i==2:
                b+=CF*cusp
    expected=np.zeros((3,2,*B.shape[2:]),complex)
    expected[0,0]=2*ww.C*ww.e**2*a*B[0,0]
    expected[1,0]=2*ww.C*g*g*b*B[0,0]
    if all(colored):
        color={(0,1):np.diag([-CF,3/2-CF]),(0,2):-np.stack([s.octet,s.direct],axis=1),
               (0,3):np.stack([s.octet,s.crossed],axis=1)}
        order=[(0,2,1,3)[k] for k in event.index]
        for i,j in combinations(range(4),2):
            z=ww.dot(event.q[i],event.q[j])/(m[i]*m[j])
            cusp=(acosh(z)-(1j*pi if i//2==j//2 else 0))/sqrt(1-1/z**2)
            expected[1,1]-=2*ww.C*g*g*cusp*color[0,order[i]^order[j]][1,0]*B[0,0]
    return expected


def generate(folder,destination,probes):
    rows,checks,previous=[],[],{}
    colored=group(probes[0])==2
    for scale in (1,2):
        _,tensor=s.full.exchange.integrals(folder/"ew-weak-lower-reference.so",scale)
        cases=[]
        for legs,(E,x) in product(probes,s.full.grid):
            event=Event(legs,E,x)
            box=cr.boxes(tensor,event,True,True,False)
            reroute=abs(box-cr.boxes(tensor,event,True,True,True)).max()
            cases.append((event,box,reroute))
        library=folder/"ew-ww-current-reference.so"
        tensor=ww.tensors(library)
        if scale!=1:
            lib=ct.CDLL(str(library.resolve()))
            lib.start.argtypes=[ct.c_double]
            lib.start.restype=ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ArithmeticError('Expected binary128 COLLIER')
        for event,box,reroute in cases:
            def independent(rotate):
                return [event.reorder(u) for u in cr.w_exchange(
                    tensor,event,True,box,scale,rotate,elastic.frame)]
            B,V=independent(False)
            rotation=max(abs(a-b).max() for a,b in zip((B,V),independent(True)))
            uv,finite,ir=V.transpose(2,0,1,3,4,5,6)
            norm=np.linalg.norm(B)
            if not norm or not np.isfinite(B).all() or not np.isfinite(V).all():
                raise ArithmeticError('Invalid amplitude')
            key=(*event.legs[:2],event.E,event.z)
            slope_error=0. if scale==1 else abs(finite-previous[key]-log(4)*ir).max()
            previous[key]=finite
            err=np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-soft(event,B)).max(),
                          slope_error,reroute,rotation])/norm
            checks.append(err)
            print(*key,scale,'errors',*err,flush=True)
            for spin in spins(event.legs):
                idx=tuple(int(k>0) for k in spin)
                labels=[*key,scale*sqrt(ww.z),*spin]
                if colored:
                    for k,c in product(range(3),range(2)):
                        tree=B[(slice(None),c,*idx)]
                        p,v=ir[(k,c,*idx)],finite[(k,c,*idx)]
                        rows.append([*labels,s.names[k],(1,8)[c],*tree.real,p.real,p.imag,v.real,v.imag])
                else:
                    b=B[(0,0,*idx)]
                    p,v=[sum(a[(slice(None),0,*idx)]) for a in (ir,finite)]
                    rows.append([*labels,b.real,p.real,p.imag,v.real,v.imag])
    worst=np.max(checks,axis=0)
    print(len(rows),'signed coefficients, max controls',*worst,flush=True)
    if not np.isfinite(worst).all() or max(worst)>1.e-10:
        raise ArithmeticError('Failed signed reference checks')
    labels='beam field energy cosine mu h1 h2 h3 h4 '
    labels+=('sector color born_ew born_gg ' if colored else 'born ')+'ir_re ir_im re im'
    with destination.open('w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(labels.split())
        writer.writerows(rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--slot',type=int,choices=range(len(TASKS)),required=True)
    parser.add_argument('--pilot',action='store_true')
    args=parser.parse_args()
    probes=TASKS[args.slot]
    generate(args.folder,args.output,probes[:1] if args.pilot else probes)
