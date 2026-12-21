#!/usr/bin/env python3
"""Independent two-component Feynman traces for gg -> gA, gZ, gh."""
import argparse
import csv
import ctypes as ct
from itertools import permutations,product
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"gluon-boson-reference"))
import bosons as b

positive = ((0,1,2),(1,2,0),(2,0,1))


def triangles(path):
    """Use the initialization of the higher-rank box library."""
    lib = ct.CDLL(str(path.resolve()))
    real = np.ctypeslib.ndpointer(float,flags="C_CONTIGUOUS")
    lib.triangle.argtypes = [real,real,real,np.ctypeslib.ndpointer(complex,shape=(2,5,5,5),flags="C_CONTIGUOUS")]
    lib.triangle.restype = ct.c_int
    def moments(shifts,inv,mass):
        out = np.empty((2,5,5,5),complex)
        code = lib.triangle(shifts,np.array(inv,float),np.full(3,mass**2),out)
        if code or not np.isfinite(out).all():
            raise ArithmeticError(("C tensor failure",code,inv,mass))
        np.testing.assert_allclose([out[0,0,1,1],out[0,0,2,2]],[.25,-.25],atol=1.e-16)
        return out
    return moments


def current(p,q,a,c):
    """Color-stripped three-gluon vertex contracted with the exchanged gluon."""
    k = b.dot(a,c)[:,:,None]*(p-q)
    k += b.dot(a,p+2*q)[:,None,None]*c
    k -= b.dot(c,2*p+q)[None,:,None]*a[:,None,:]
    return k/b.dot(p+q,p+q)


def triangle(tensor,event,indices,order):
    i,j,k = indices
    P = [event.P[i]+event.P[j],event.P[k],event.P[3]]
    pol = [current(event.P[i],event.P[j],event.spin[i],event.spin[j]).reshape(-1,4),
           event.spin[k],event.spin[3]]
    species = ['G','G',event.particles[3]]
    shifts = np.cumsum([P[v] for v in order],axis=0)
    shifts[2] = 0.
    inv = [b.dot(P[0],P[0]),0.,event.sq[3]]
    result = np.zeros((2,*map(len,pol)),complex)
    for f,m in b.quarks.items():
        moments = tensor(shifts[:2],[inv[v] for v in order],m)
        c = b.charges(species[2],f)
        links = [{(a,d):b.link(pol[v],species[v]=='h',shifts[h],m,a,d)
                  for a,d in product(range(2),repeat=2)} for h,v in enumerate(order)]
        for states in product(range(2),repeat=3):
            path = zip(states,states[1:]+states[:1])
            A,B,C = [link[key] for link,key in zip(links,path)]
            left = np.einsum("bjrc,aics->abrsij",B,A)
            term = np.einsum("abrsij,zijk,cksr->zabc",left,moments,C,optimize=True)
            axes = [0,*[order.index(v)+1 for v in range(3)]]
            result += c[states[order.index(2)]]*term.transpose(axes)
        if species[2]=='h':
            # At rank two the three positions for the single mass give
            # the coefficients +2,-2,-2 of k.k times a.c per chirality.
            result[1] += m*(c[0]+c[1])*b.dot(pol[0],pol[1])[:,:,None]
    axes = [0,*[indices.index(v)+1 for v in range(3)],4]
    raw = result.reshape(2,*[event.shape[v] for v in indices],event.shape[3])
    sign = 1 if indices in positive else -1
    return -1j*sign*b.gs*b.coupling*b.TR*raw.transpose(axes)


def ward(event,v):
    return max(abs(np.take(v,axis.index("q"),axis=k)).max()
               for k,axis in enumerate(event.labels) if "q" in axis)


def evaluate(event,box,tri,rotate):
    # Arrow 123 carries tr(T3 T2 T1)=(d-if)/4 with positive f123.
    D,F,R = np.zeros((3,2,*event.shape),complex)
    scale = 0.
    for tail in permutations((1,2,3)):
        order = (0,*tail)
        if rotate:
            order = order[1:]+order[:1]
        sgn = 1 if tuple(v for v in order if v!=3) in positive else -1
        term = b.gs/(4*b.TR)*b.polygon(event,box,order)
        D += term
        F -= 1j*sgn*term
        scale = max(scale,np.max(abs(term[1])))
    for indices in positive:
        for order in ((0,1,2),(0,2,1)):
            if rotate:
                order = order[1:]+order[:1]
                indices_use = indices[1],indices[0],indices[2]
            else:
                indices_use = indices
            term = triangle(tri,event,indices_use,order)
            R += term
            scale = max(scale,np.max(abs(term[1])))
    A = F+R
    uv = max(np.max(abs(h[0])) for h in (D,F,R))
    forbidden = {"gA":max(np.max(abs(F)),np.max(abs(R))),"gZ":0.,"gh":np.max(abs(D))}
    test = np.array([uv,ward(event,D[1]),ward(event,A[1]),forbidden[event.name]])/scale
    return D[1],F[1],R[1],test,scale


def coefficients(d,f):
    return d.real,d.imag,f.real,f.imag,40/3*abs(d)**2+24*abs(f)**2


def generate(folder,output):
    b.check_trace()
    boxes = b.integral_library(folder/"box.so")
    tri = triangles(folder/"triangle.so")
    linear,circular,errors = [],[],[]
    for name,(E,z) in product(("A","Z","h"),b.grid):
        event = b.Event(("G",name),E,z)
        event.name = "g"+name
        D,F,R,check,scale = evaluate(event,boxes,tri,False)
        H,K,L,other,_ = evaluate(event,boxes,tri,True)
        shifted = max(np.max(abs(x-y)) for x,y in zip((D,F,R),(H,K,L)))/scale
        controls = [*np.maximum(check,other),shifted]
        errors.append(controls)
        print(event.name,E,"UV, d and f Ward, charge conjugation, cyclic",*controls,flush=True)
        print("f Ward before summing",ward(event,F)/scale,ward(event,R)/scale,flush=True)
        for spins in product(*event.labels):
            if 'q' in spins:
                continue
            index = tuple(ax.index(h) for ax,h in zip(event.labels,spins))
            d,f,t = (x[index] for x in (D,F,R))
            linear.append([event.name,E,z,b.mz,*spins,*coefficients(d,f+t),f.real,f.imag,t.real,t.imag])
        helicities,U = b.helicity(event,D)
        _,V = b.helicity(event,F+R)
        for idx in np.ndindex(U.shape):
            h = [s[j] for s,j in zip(helicities,idx)]
            circular.append([event.name,E,z,b.mz,*h,*coefficients(U[idx],V[idx])])
        print("avg",np.sum(40/3*abs(U)**2+24*abs(V)**2)/256,flush=True)
    if len(circular)!=144 or len(linear)!=144 or not np.isfinite(errors).all() or np.max(errors)>1.e-9:
        raise ArithmeticError("Failed controls")
    for name,keys,data in (("reference","p1 p2 p3 p4 d_re d_im f_re f_im square box_re box_im tri_re tri_im",linear),
                           ("circular","h1 h2 h3 h4 d_re d_im f_re f_im square",circular)):
        with (output/(name+".csv")).open("w") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(("pair energy cosine mu "+keys).split())
            writer.writerows(data)
    print("144 signed d and f amplitudes per basis, maximum residuals",np.max(errors,axis=0))


def forward(folder,output):
    """Repeat a signed projection with a cyclic routing check at both ends."""
    b.check_trace()
    boxes = b.integral_library(folder/"box.so")
    tri = triangles(folder/"triangle.so")
    with (output/"forward.csv").open("w") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow(("energy","cosine","f_re","f_im","cyclic_difference"))
        for delta,sign in product((1.e-4,1.e-6,1.e-8), (1,-1)):
            z=sign*(1-delta)
            event=b.Event(("G","Z"),500,z)
            event.name="gZ"
            slot=tuple(ax.index(h) for ax,h in zip(event.labels,"xxty"))
            values=[]
            for rotate in (False,True):
                _,box,joined,controls,_=evaluate(event,boxes,tri,rotate)
                if not np.isfinite(controls).all() or max(controls)>1.e-9:
                    raise ArithmeticError("Failed forward controls")
                values.append(box[slot]+joined[slot])
            value=values[0]
            difference=abs(values[1]-value)
            if not np.isfinite(difference) or difference>2.e-8*abs(value):
                raise ArithmeticError("Unresolved cyclic check")
            writer.writerow((500,z,value.real,value.imag,difference))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--forward",action="store_true")
    args = parser.parse_args()
    (forward if args.forward else generate)(args.folder,args.output)
