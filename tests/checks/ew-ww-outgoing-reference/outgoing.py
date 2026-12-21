#!/usr/bin/env python3
"""Signed Feynman validation of physical boson loops at the outgoing W pair."""
import argparse
import csv
from itertools import product
from math import acosh, pi, sqrt, tanh
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'ew-ww-current-reference'))
from current import tensors
from reference import (C, e, g, cw, sw, vev, w, z, h, mw, WW, adj, dot, helicities,
                       inputs, matrix, metric, sigma, spinors)

mass2 = {'-': w, '+': w, 'A': 0., 'Z': z, 'h': h}
coupling = {'A': e, 'Z': g*cw}
opposite = {'+': '-', '-': '+', 'A': 'A', 'Z': 'Z', 'h': 'h'}
groups = ['photon', 'weak', 'mixed', 'pair', 'single']
zero = (0, 0, 0)
powers = [zero, (1, 0, 0), (0, 1, 0), (0, 0, 1)]


def multiply(a, b):
    """Matrix product of polynomials in energy, parallel and transverse momentum."""
    out = {}
    for (i,j,k), A in a.items():
        for (u,v,t), B in b.items():
            key = (i+u, j+v, k+t)
            if key in out:
                out[key] += A @ B
            else:
                out[key] = A @ B
    return out


def projector(kind, p, metric, full):
    """Factor out i. Include the vector propagator sign here."""
    if kind == 'h':
        return {zero: np.ones((1, 1))}
    out = {zero: -np.diag(metric)}
    if full and kind != 'A':
        column = {k: x[:, None] for k,x in zip(powers,p)}
        row = {k: x[None, :]/mass2[kind] for k,x in zip(powers,p)}
        product = multiply(column,row)
        product[zero] += out[zero]
        out = product
    return out


def cubic(kind, p, X, metric):
    """One external product X. Both open indices follow the order in kind."""
    n, a, b = kind
    if 'h' in kind:
        if n=='h':
            v = np.full((len(X),1,1), -3*h/vev) if a=='h' else \
                np.repeat((2*mass2[a]/vev*np.diag(metric))[None],len(X),axis=0)
        else:
            v = X*metric*(2*mass2[n]/vev)
            v = v[:,None,:] if a=='h' else v[:,:,None]
        return {zero: v}
    # Cyclic order W-, W+, neutral with all momenta outgoing.
    neutral, = (u for u in kind if u in coupling)
    sign = 1 if kind[(kind.index('-')+1)%3]=='+' else -1
    q,r,t = p
    v = X*metric
    T = (v[None, :, :, None]*((q-r)*metric)[:,None,None,:]
         + ((r-t) @ v.T)[:,:,None,None]*np.diag(metric)
         + ((t-q)*metric)[:,None,:,None]*v[None,:,None,:])
    return dict(zip(powers,sign*coupling[neutral]*T))


def quartic(kind, X, Y, metric):
    """External X and Y, followed by two open links."""
    a,b,l,r = kind
    if 'h' in kind:
        assert kind.count('h') == 2
        if a=='h' or b=='h':
            U = (Y if a=='h' else X)*metric
            v = U[:,None,:] if l=='h' else U[:,:,None]
        else:
            v = ((X*metric)*Y).sum(axis=1)[:,None,None]
        return {zero: (2*w/vev**2)*v}
    A = ((X*metric)*Y).sum(axis=1)[:,None,None]*np.diag(metric)
    B = (X*metric)[:,:,None]*(Y*metric)[:,None,:]
    D = B.transpose(0,2,1)
    if kind.count('-')==2:
        v = g*g*((2 if a==b else -1)*A+(2 if a==l else -1)*B+(2 if a==r else -1)*D)
    else:
        m,n = (coupling[j] for j in kind if j in coupling)
        def pair(other):
            return -2 if (a in coupling)==(other in coupling) else 1
        v = m*n*(pair(b)*A+pair(l)*B+pair(r)*D)
    return {zero: v}


def sources(energy, dimension):
    """Basis in the pair rest frame. Axis 1 is along W- and axis 2 is transverse."""
    E=energy/2
    k=sqrt(E*E-w)
    t, p, a = np.eye(dimension)[:3]
    X=(k*t+E*p)/mw
    Y=(k*t-E*p)/mw
    # Form factors for time/axial sources with LL or TT, and transverse
    # sources with LT or TL. Scalar amplitudes use the first two pairs.
    return [np.stack(z) for z in ([t,t,p,p,a,a],[X,a,X,a,X,a],[Y,a,Y,a,a,Y])]


def cycles(neutral):
    for u in ('A','Z','h'):
        yield 'photon' if u=='A' else 'weak', None, [u,'-','-'], 1
    if neutral=='Z':
        for l,r in (('Z','h'),('h','Z')):
            yield 'mixed', None, ['+',l,r], 1
    if neutral=='h':
        for l in ('Z','h'):
            yield 'mixed', None, ['+',l,l], 1
    yield 'pair', 0, ['-','-'], 1
    if neutral=='h':
        for l in ('Z','h'):
            yield 'pair', 0, [l,l], .5
    for i in (1,2):
        for l in (('h',) if neutral=='h' else ('A','Z')):
            yield 'single', i, [l,'-' if i==1 else '+'], 1


def routing(energy, i):
    E=energy/2
    k=sqrt(E*E-w)
    A=np.array([-energy,0.,0.,0.])
    X=np.array([E,k,0.,0.])
    Y=np.array([E,-k,0.,0.])
    if i is None:
        return [X,-Y], [w,energy**2,w]
    return [[A,X,Y][i]], [[energy**2,w,w][i]]


def numerator(energy, neutral, i, links, shifts, D, axis, full, reroute):
    kinds = [neutral,'-','+']
    X = sources(energy,D)
    metric = np.array([1.]+[-1.]*(D-1))
    if neutral=='h':
        X=[x[:2] for x in X]
    t,p,a = np.eye(D)[[0,1,axis]]
    origin = np.zeros(D)
    k = np.stack([origin,t,p,a])
    # Use a single momentum origin throughout each cycle.
    edges = [k.copy()]
    for q in shifts:
        u = k.copy()
        u[0,:4] = q
        edges.append(u)
    if reroute:
        for x in edges[:-1]:
            x[0] -= edges[-1][0]
        edges[-1][0] = 0
    P = [projector(x,p,metric,full) for x,p in zip(links,edges)]
    def interaction(external, arriving, leaving):
        # labels on a line are taken at the outgoing endpoint
        kind = (kinds[external],opposite[links[arriving]],links[leaving])
        L,R = edges[arriving],edges[leaving]
        return cubic(kind,(L-R,-L,R),X[external],metric)
    if i is None:
        # U -> W+ -> R -> neutral -> L -> W- -> U
        chain = [P[0], interaction(2,0,2), P[2], interaction(0,2,1), P[1], interaction(1,1,0)]
        sign = -1
    else:
        j,l = (n for n in range(3) if i!=n)
        kind = [kinds[j],kinds[l],opposite[links[0]],links[1]]
        chain = [P[0],quartic(kind,X[j],X[l],metric),P[1],interaction(i,1,0)]
        sign = 1
    M=chain[0]
    for N in chain[1:]:
        M=multiply(M,N)
    out={}
    # A pair of adjacent longitudinal links contracts a cubic vector
    # vertex down to at most one power of k. Loop rank cannot exceed six.
    scale = max(1., *(np.max(abs(v))*energy**sum(q) for q,v in M.items()))
    for (t,p,a),v in M.items():
        if a%2:
            continue
        c = sign*np.trace(v,axis1=-2,axis2=-1)
        if t+p+a>6:
            if np.max(abs(c))*energy**(t+p+a) > 1.e-11*scale:
                raise ValueError(f'uncanceled power {t,p,a} {c}')
            continue
        out[t,p,a] = c
    return out


def integral(tensor, energy, neutral, i, links, reroute):
    shifts, inv = routing(energy,i)
    masses=[mass2[j] for j in links]
    if reroute:
        q = [u-shifts[-1] for u in [np.zeros(4),*shifts[:-1]]]
        jac = tensor(q,inv[-1:]+inv[:-1],masses[-1:]+masses[:-1])
        ir = tensor(q,inv[-1:]+inv[:-1],masses[-1:]+masses[:-1],1)[1]-jac[1]
    else:
        jac = tensor(shifts,inv,masses)
        ir = tensor(shifts,inv,masses,1)[1]-jac[1]
    moments = np.stack([*jac,ir])
    result = np.zeros((2,3,2 if neutral=='h' else 6),complex)
    for full in (False,True):
        for axis in (2,3):
            four = numerator(energy,neutral,i,links,shifts,4,axis,full,reroute)
            if full:
                five = numerator(energy,neutral,i,links,shifts,5,axis,full,reroute)
            for ix,A in four.items():
                I=moments[(slice(None),*ix)]
                n=ix[2]//2
                # Convert one Cartesian moment to the transverse radial moment.
                # Restore 1/(D-2) for parallel and (D-3)/(D-2) for orthogonal.
                weight = (1.,2.,8/3,16/5)[n]/2
                result[int(full)] += weight*I[:,None]*A
                if full:
                    derivative = (1 if axis==2 else -1)-(0.,1.,1.5,11/6)[n]
                    result[1,1] += weight*I[0]*(derivative*A-2*(five[ix]-A))
    return result


def integrals(tensor, energy, reroute):
    out = {}
    for b in ('A','Z','h'):
        for name,i,links,factor in cycles(b):
            value=C*factor*integral(tensor,energy,b,i,links,reroute)
            out[b,name] = out.get((b,name),0.)+value
    return out


def rows(data, energy, m, cosine):
    E=energy/2
    s=energy**2
    k=sqrt(E*E-w)
    sine=sqrt(1-cosine**2)
    along=np.array([0.,sine,0.,cosine])
    x=np.array([0.,cosine,0.,-sine])
    y=np.array([0.,0.,1.,0.])
    p1=np.array([E,0.,0.,sqrt(E*E-m*m)])
    p3=np.array([E,k*sine,0.,k*cosine])
    p4=metric*p3
    t=p1-p3
    def transverse(V):
        return np.array([x @ V,y @ V])
    for hs in helicities:
        a,b,c,d=hs
        u,v=spinors(E,m,a,b)
        X,Y=WW(E,k,cosine,c,d)
        L,R=v[0] @ sigma @ u[0], v[1] @ adj @ u[1]
        A=metric*(-e)*(L+R)/s
        Z=metric*(g/cw)*(-.5*L+sw*sw*(L+R))/(s-z)
        H=m/vev*(v[0] @ u[1]+v[1] @ u[0])/(s-h)
        J=dot(X,Y)*(p3-p4)+2*dot(X,p4)*Y-2*dot(Y,p3)*X
        tree=e*dot(A,J)+g*cw*dot(Z,J)+g*mw*H*dot(X,Y)
        exchange=tree
        tree-=g*g/(2*dot(t,t))*(v[0]@matrix(Y)@matrix(t,adj)@matrix(X)@u[0])
        if abs(tree.imag)>1.e-13:
            raise ValueError("Complex Born amplitude")
        ll=int(c==0 and d==0)
        tt=transverse(X)@transverse(Y) if c and d else 0.
        out=np.zeros((len(groups),2,3),complex)
        for (b,name),M in data.items():
            idx=groups.index(name)
            if b=='h':
                out[idx] += H*(M @ np.array([ll,tt]))
            else:
                U=A if b=='A' else Z
                weights = np.array([U[0]*ll,U[0]*tt,U@along*ll,U@along*tt,
                                    transverse(U)@transverse(Y) if not c else 0.,
                                    transverse(U)@transverse(X) if not d else 0.])
                out[idx,0] += M[0] @ weights
                if b=='Z':
                    weights[:2] *= 1-s/z
                out[idx,1] += M[1] @ weights
        chi=acosh(s/(2*w)-1)
        soft=2*C*e**2*(chi-1j*pi)/tanh(chi)
        np.testing.assert_allclose(out[0,1,2],soft*exchange,atol=5.e-14,rtol=1.e-10)
        np.testing.assert_allclose(out[1:,:,2],0.,atol=1.e-15)
        yield hs, tree.real, out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library', type=Path)
    parser.add_argument('output', type=Path)
    args=parser.parse_args()
    tensor=tensors(args.library)
    with args.output.open('w') as f:
        table=csv.writer(f,lineterminator='\n')
        table.writerow(['beam','energy','cosine','h1','h2','h3','h4','born',
                        *('_'.join(t) for t in product(groups,('dual','full'),('uv','re','im','ir_re','ir_im')))])
        for E in (400,500,750):
            data=integrals(tensor,E,False)
            alternate=integrals(tensor,E,True)
            err=np.zeros((5,2,3))
            for beam,cosine in product(('e','x'),(-.64,.3,.79)):
                m=float(inputs['Me']) if beam=='e' else 35.
                for (hs,tree,out),(_,_,other) in zip(rows(data,E,m,cosine),rows(alternate,E,m,cosine)):
                    np.testing.assert_allclose(out,other,atol=5.e-13,rtol=1.e-11)
                    err=np.maximum(err,abs(out-other))
                    if np.max(abs(out[:,:,0].imag)) > 1.e-12:
                        raise ValueError('Imaginary UV pole')
                    table.writerow([beam,E,cosine,*hs,tree,*(v for a,b,c in out.reshape(-1,3)
                                                           for v in (a.real,b.real,b.imag,c.real,c.imag))])
            print(E,'rerouting maximum',err.max(), 'full', err[:,1,:],flush=True)


if __name__=='__main__':
    main()
