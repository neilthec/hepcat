#!/usr/bin/env python3
"""Cartesian tensor validation of boson exchange boxes in W pair production."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product
from math import sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'ew-ww-outgoing-reference'))
import outgoing as V
from reference import (C, e, g, cw, sw, vev, w, z, h, mw, WW, adj, dot,
                       inputs, matrix, metric, sigma, spinors)

groups=['one','two','three','contact']
zero=(0,0,0,0)
powers=[zero,*map(tuple,np.eye(4,dtype=int).tolist())]
Wspins=list(product((-2,0,2),repeat=2))
es=list(product((-1,1),repeat=2))
masses=V.mass2

def tensors(path):
    lib = ct.CDLL(str(path.resolve()))
    lib.start.argtypes = [ct.c_double]
    lib.start.restype = ct.c_int
    if lib.start(z) != 113:
        raise RuntimeError("Use 113-bit COLLIER")
    doubles = np.ctypeslib.ndpointer(float, flags="C_CONTIGUOUS")
    lib.moments.argtypes = [ct.c_int, doubles, doubles, doubles, ct.c_int,
                            np.ctypeslib.ndpointer(complex, shape=(2,8,8,8,8),flags="C_CONTIGUOUS")]
    lib.moments.restype = ct.c_int

    @lru_cache(None)
    def tensor(q, inv, sq):
        m=np.empty((2,8,8,8,8),complex)
        args=(len(sq),np.array(q,float),np.array(inv,float),np.array(sq,float))
        code=lib.moments(*args,0,m)
        if code or not np.isfinite(m).all():
            raise ArithmeticError(f"COLLIER failure {code} at {inv}, squared masses {sq}")
        r=np.zeros_like(m)
        if 0. in sq:
            code=lib.moments(*args,1,r)
            if code or not np.isfinite(r).all():
                raise ArithmeticError(f"IR failure {code} at {inv}, squared masses {sq}")
            r-=m
        return np.stack([*m,r[1]])
    return tensor


def cycles():
    """Order the two ends from positron to electron along the fermion line."""
    neutral=('A','Z','h')
    for a,b in product(neutral,repeat=2):
        for first in ('-','+'):
            yield 'one', a,b,first,V.opposite[first]
        if (a=='h')==(b=='h'):
            yield 'contact',a,b,None,None
    for a in neutral:
        yield 'one','+','-','+',a
        yield 'two','+',a,'+',None
        yield 'two',a,'-','-',None
        yield 'three',a,a,'+',None
    yield 'three','+','-','-',None
    yield 'contact','+','-',None,None


def couplings(label,m):
    if label in ('+','-'):
        return (g/sqrt(2),0.)
    if label=='h':
        return (-m/vev,)*2
    if label=='A':
        return (-e,)*2
    return (g/cw*(-.5+sw*sw),g/cw*sw*sw)


def multiply(A,B):
    out={}
    for i,x in A.items():
        for j,y in B.items():
            key=tuple(a+b for a,b in zip(i,j))
            if key in out:
                out[key]+=x@y
            else:
                out[key]=x@y
    return out


def projector(field,q,G,full):
    if field=='h':
        return {zero:np.ones((1,1))}
    out={zero:-np.diag(G)}
    if full and field!='A':
        col=dict(zip(powers,q[:,:,None]))
        row=dict(zip(powers,q[:,None,:]/masses[field]))
        p=multiply(col,row)
        p[zero]+=out[zero]
        out=p
    return out


def cubic(first,L,R,l,r,X,G):
    # External first, then two internal lines. All momenta outgoing.
    if 'h' in (L,R):
        x=X*G*(2*w/vev)
        return {zero:x[:,None,:] if L=='h' else x[:,:,None]}
    kind=(first,L,R)
    strength=V.coupling[L if L in V.coupling else R]
    if kind[(kind.index('-')+1)%3]!='+':
        strength*=-1
    q=-l-r
    v=X*G
    value=(v[None,:,:,None]*((q-l)*G)[:,None,None,:]
         + ((l-r)@v.T)[:,:,None,None]*np.diag(G)
         + ((r-q)*G)[:,None,:,None]*v[None,:,None,:])
    return dict(zip(powers,strength*value))


def bosons(cycle,K,shifts,W,G,full):
    group,A,B,first,M=cycle
    right=-K.copy()
    right[0,:4]=-shifts[-1]
    y=projector(B,right,G,full)
    if group=='three':
        return y
    left=K.copy()
    left[0,:4]=shifts[-3 if group=='one' else -2]
    x=projector(A,left,G,full)
    a,b=V.opposite[A],V.opposite[B]
    if group=='contact':
        v=V.quartic(['-','+',a,b],W['-'],W['+'],G)[V.zero]
        return multiply(multiply(x,{zero:-v}),y)
    if group=='two':
        v=cubic(first,a,b,-left,-right,W[first],G)
        return multiply(multiply(x,v),y)
    mid=K.copy()
    mid[0,:4]=shifts[-2]
    second=V.opposite[first]
    l=cubic(first,a,M,-left,mid,W[first],G)
    r=cubic(second,V.opposite[M],b,-mid,-right,W[second],G)
    x=multiply(x,l)
    y=multiply(r,y)
    return multiply(multiply(x,projector(M,mid,G,full)),y)


def setup(cycle,p1,p2,P,m):
    group,A,B,first,M=cycle
    s=4*p1[0]**2
    x=m*m
    zero4=np.zeros(4)
    def diff(u,v):
        return x+w-2*dot(u,v)
    if group=='contact':
        shifts=[zero4,p2,-p1]
        inv=[x,s,x]
        sq=[x if A!='+' else 0.,masses[A],masses[B]]
    elif group=='one':
        shifts=[zero4,p2,p2-P[first],-p1]
        inv=[x,w,w,x,diff(p2,P[first]),s]
        sq=[x if A!='+' else 0.,masses[A],masses[M],masses[B]]
    elif group=='two':
        Y=P[V.opposite[first]]
        shifts=[zero4,-Y,p2-Y,-p1]
        inv=[w,x,w,x,diff(p2,Y),diff(p1,Y)]
        sq=[x if B!='-' else 0.,x if A!='+' else 0.,masses[A],masses[B]]
    else:
        Y=P[V.opposite[first]]
        shifts=[zero4,-Y,-p1-p2,-p1]
        inv=[w,w,x,x,s,diff(p1,Y)]
        sq=[0.,x,0.,w] if A=='+' else [x,0.,x,masses[A]]
    return np.array(shifts),inv,sq


def line_ends(cycle):
    group,A,B,first,M=cycle
    fields=[A]
    if group=='three':
        fields.append(first)
    if group in ('three','two'):
        fields.append(V.opposite[first])
    fields.append(B)
    return fields


def pair_word(vertices,coeff):
    # Each vector entry is one of the external products, one momentum
    # coefficient, or an open index. Drop pairs along extra orthogonal
    # directions before multiplying the remaining two-component matrices.
    # A scalar vertex or a mass insertion switches the two-component
    # spinor space. Chiral couplings act before traversing the vertex.
    result={}
    for i in (0,1):
        for mask in product((False,True),repeat=len(vertices)//2):
            j=i
            factor=1.
            chain=[]
            for n,field in enumerate(vertices):
                if n%2==0:
                    factor*=coeff[n//2][j]
                    if field=='h':
                        j=1-j
                    else:
                        chain.append((n,j))
                elif mask[n//2]:
                    factor*=field
                    j=1-j
                else:
                    chain.append((n,1-j))
            if factor==0:
                continue
            result.setdefault((i,j,tuple(chain)),0.)
            result[i,j,tuple(chain)]+=factor
    return result


def fermi(cycle,K,shifts,sq,W,m,D,spin):
    fields=line_ends(cycle)
    count=len(fields)-1
    left=1 if fields[0]=='h' else D
    right=1 if fields[-1]=='h' else D
    nW=1 if count==1 else 9
    vertices=[fields[0]]
    for i in range(count):
        vertices.extend([sqrt(sq[count-1-i]),fields[i+1]])
    coeff=[couplings(f,m) for f in fields]
    basis={}
    for n,field in enumerate(vertices):
        if n%2:
            A=K.copy()
            A[0,:4]=shifts[count-(n+1)//2]
            basis[n]=A[:,None,None,None,:]
        elif n==0:
            basis[n]=np.eye(D)[None,None,:,None,:]
        elif n==2*count:
            basis[n]=np.eye(D)[None,None,None,:,:]
        elif field!='h':
            basis[n]=W[field][None,:,None,None,:]
    def entries(n,chirality):
        p=basis[n]
        val=np.einsum('...i,ijk->...jk',p[...,:4],sigma if chirality==0 else adj)
        def put(x):
            return {key:A for key,A in zip(powers,x) if A.any()}
        out={0:put(val)}
        for d in range(4,D):
            if p[...,d].any():
                out[d-3]=put(p[...,d,None,None]*np.eye(2))
        return out
    factors={(n,j):entries(n,j) for n in basis for j in (0,1)}
    out={}
    for (i,j,seq),factor in pair_word(vertices,coeff).items():
        options=[factors[n,k] for n,k in seq]
        for labels in product(*options):
            if any(labels.count(n)%2 for n in (1,2)):
                continue
            # Bit d-4 records an unpaired insertion along axis d. Move
            # these through the ordinary products by X adj(Y) = -Y adj(X)
            # for orthogonal X,Y, and use -1 for a matched spacelike pair.
            mask=0
            value={zero:np.eye(2)[None,None,None,:,:]}
            for (n,k),a in zip(seq,labels):
                if a:
                    if bin(mask>>(a-1)).count("1")%2:
                        sign=-1
                    else:
                        sign=1
                    mask^=1<<(a-1)
                    mode=factors[n,k][a]
                elif bin(mask).count("1")%2:
                    sign=-1
                    mode=factors[n,1-k][0]
                else:
                    sign=1
                    mode=factors[n,k][0]
                value=multiply(value,mode)
                if sign==-1:
                    value={q:-v for q,v in value.items()}
            particle,anti=spin
            for q,v in value.items():
                y=factor*np.einsum('ia,nlrab,ib->nilr',anti[:,i],v,particle[:,j])
                if q not in out:
                    out[q]=np.zeros((nW,4,left,right),complex)
                out[q]+=y
    return out


@lru_cache(None)
def summed(p,q):
    tot=np.array(p)[:,None,:]+np.array(q)[None,:,:]
    if tot.sum(axis=2).max()>7:
        raise ArithmeticError("Tensor rank exceeds seven")
    valid=tot[:,:,3]%2==0
    return (*np.where(valid),tuple(tot[valid].T))


def combine(I,F,B,normal):
    f,b,ix=summed(tuple(F),tuple(B))
    W=I[(slice(None),*ix)]
    if normal:
        eps=-2*np.array([0,1,1+1/3,1+1/3+1/5])[ix[3]//2]
        W[1]+=W[0]*eps
    pf=np.stack(list(F.values()))
    pb=np.stack(list(B.values()))
    if pb.ndim==3:
        pb=pb[:,None]
    return C*np.einsum('pt,tnilr,tnlr->pin',W,pf[f],pb[b],optimize=True)


def check_rank(B,E,cycle):
    # Contracting the two longitudinal products at a cubic vector vertex
    # removes the highest powers in the common loop momentum. Only the
    # one-fermion boxes can nominally reach rank nine before this step.
    if cycle[0]!='one':
        return
    high=[q for q in B if sum(q)>6]
    if high:
        scale=max(np.max(abs(v))*E**sum(q) for q,v in B.items())
        for q in high:
            if np.max(abs(B[q]))*E**sum(q)>1.e-11*scale:
                raise ArithmeticError(f"Uncanceled coefficient {q} for {cycle}")
            del B[q]


def project(cycle,tensor,E,m,p1,p2,P,X,spin,route,check_angles):
    shifts,inv,sq=setup(cycle,p1,p2,P,m)
    if route:
        shifts=shifts-shifts[-1]
        new=[np.zeros(4),*shifts[:-1]]
        alt=inv[3:4]+inv[:3]+inv[5:]+inv[4:5] if len(sq)==4 else inv[-1:]+inv[:-1]
        I=tensor(tuple(map(tuple,new[1:])),tuple(alt),tuple(sq[-1:]+sq[:-1]))
    else:
        I=tensor(tuple(map(tuple,shifts[1:])),tuple(inv),tuple(sq))
    result=np.zeros((2,3,4,9),complex)
    # The normal angular average is (Ny+(D-4)*Nextra)/(D-3).
    # Its first derivative in epsilon uses affine interpolation of the
    # single internal index trace. The radial derivative is in combine.
    samples=[(4,2,4.),(5,2,-2.),(5,4,-4.),(6,4,2.)]
    seen={}
    if check_angles:
        samples.extend([(6,2,0.),(7,4,0.),(5,None,0.)])
    for D,axis,weight in samples:
        K=np.zeros((5,D))
        K[1:]=np.eye(D)[[0,1,3,axis or 2]]
        if axis is None:
            K[-1]=(K[-1]+np.eye(D)[4])/sqrt(2)
        W={label:np.pad(x,((0,0),(0,D-4))) for label,x in X.items()}
        G=np.array([1.]+[-1.]*(D-1))
        F=fermi(cycle,K,shifts,sq,W,m,D,spin)
        if D==4:
            B=bosons(cycle,K,shifts,W,G,False)
            result[0]=combine(I,F,B,False)
        B=bosons(cycle,K,shifts,W,G,True)
        check_rank(B,E,cycle)
        R=combine(I,F,B,D==4)
        # Keep the unweighted Cartesian moments for independent checks.
        if check_angles:
            seen[D,axis]=combine(I,F,B,False) if D==4 else R
        if D==4:
            result[1]=R
        result[1,1]+=weight*R[0]
    if check_angles:
        for D,axis in ((4,2),(5,4)):
            np.testing.assert_allclose(seen[D,axis]+seen[D+2,axis],
                                       2*seen[D+1,axis],rtol=1.e-11,atol=1.e-12)
        np.testing.assert_allclose(seen[5,2]+seen[5,4],
                                   2*seen[5,None],rtol=1.e-11,atol=1.e-12)
    return result


def point(tensor,energy,m,cosine,route=False,check_angles=False):
    E=energy/2
    sine=sqrt(1-cosine**2)
    k=sqrt(E*E-w)
    p1=np.array([E,0.,0.,sqrt(E*E-m*m)])
    p2=p1*metric
    p3=np.array([E,k*sine,0.,k*cosine])
    p4=p3*metric
    P={'-':p3,'+':p4}
    x,y=np.array([WW(E,k,cosine,c,d) for c,d in Wspins]).transpose(1,0,2)
    X={'-':x,'+':y}
    spin=np.array([spinors(E,m,a,b) for a,b in es]).transpose(1,0,2,3)
    tree=np.empty((4,9))
    t=p1-p3
    s=energy**2
    for i,(u,v) in enumerate(zip(*spin)):
        L,R=v[0] @ sigma @ u[0],v[1] @ adj @ u[1]
        A=metric*(-e)*(L+R)/s
        Z=metric*(g/cw)*(-.5*L+sw*sw*(L+R))/(s-z)
        H=m/vev*(v[0] @ u[1]+v[1] @ u[0])/(s-h)
        for j,(a,b) in enumerate(zip(x,y)):
            J=dot(a,b)*(p3-p4)+2*dot(a,p4)*b-2*dot(b,p3)*a
            born=e*dot(A,J)+g*cw*dot(Z,J)+g*mw*H*dot(a,b)
            born-=g*g/(2*dot(t,t))*(v[0]@matrix(b)@matrix(t,adj)@matrix(a)@u[0])
            tree[i,j]=born.real
    loop=np.zeros((4,2,3,4,9),complex)
    for cycle in cycles():
        group=groups.index(cycle[0])
        result=project(cycle,tensor,E,m,p1,p2,P,X,spin,route,check_angles)
        loop[group]+=result
    return tree,loop


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--check-angles',action='store_true')
    parser.add_argument('--one',action='store_true')
    parser.add_argument('--reroute',action='store_true')
    args=parser.parse_args()
    tensor=tensors(args.library)
    with args.output.open('w') as f:
        table=csv.writer(f,lineterminator='\n')
        table.writerow(['beam','energy','cosine','h1','h2','h3','h4','born',
                        *('_'.join(t) for t in product(groups,('dual','full'),('uv','re','im','ir_re','ir_im')))])
        for E,beam,cosine in product((400,500,750),('e','x'),(-.64,.3,.79)):
            m=float(inputs['Me']) if beam=='e' else 35.
            tree,loop=point(tensor,E,m,cosine,args.reroute,args.check_angles)
            if not np.isfinite(loop).all() or np.max(abs(loop[:,:,0].imag))>1.e-12:
                raise ArithmeticError('Non-finite loop value or imaginary UV pole')
            for i,(a,b) in enumerate(es):
                for j,(c,d) in enumerate(Wspins):
                    row=loop[:,:,:,i,j].reshape(-1,3)
                    table.writerow([beam,E,cosine,a,b,c,d,tree[i,j],*(v for u,y,x in row
                                 for v in (u.real,y.real,y.imag,x.real,x.imag))])
            print(E,beam,cosine,'peak',np.max(abs(loop),axis=(1,3,4)),flush=True)
            f.flush()
            if args.one:
                break


if __name__=='__main__':
    main()
