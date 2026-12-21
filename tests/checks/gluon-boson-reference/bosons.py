#!/usr/bin/env python3
"""Closed quark traces for gluon fusion to two bosons, two-component Feynman rules."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import permutations,product
from math import pi,sqrt
from pathlib import Path
import sys

import mpmath as mp
import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'gluon-lepton-reference'))
import leptons

model = {key.strip():float(value) for key,value,*_ in
         (line.split('|') for line in (here.parents[2]/'models/vars1.mdl').read_text().splitlines()[3:]
          if '|' in line)}
mw,sw,mh,e,gs = (model[k] for k in ('MW','SW','Mh','EE','GG'))
cw = sqrt(1-sw*sw)
mz,vev = mw/cw,2*mw*sw/e
mass = {'G':0.,'A':0.,'Z':mz,'W+':mw,'W-':mw,'h':mh}
quarks = {f:model['Mtp' if f=='t' else 'M'+f] for f in 'udcsbt'}
doublets = [('u','d'),('c','s'),('t','b')]
coupling = gs**2/(16*pi*pi)
TR = .5
pairs = [('A','A'),('A','Z'),('A','h'),('Z','h'),('Z','Z'),('W+','W-'),('h','h')]
grid = [(300.,.3),(500.,-.4),(800.,.27)]

identity = np.eye(2,dtype=complex)
sigma = np.array([identity,[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
metric = np.array([1.,-1.,-1.,-1.])
adj = metric[:,None,None]*sigma


def integral_library(path):
    lib = ct.CDLL(str(path.resolve()))
    lib.start.argtypes = [ct.c_double]
    lib.start.restype = ct.c_int
    if lib.start(mz*mz)!=113:
        raise ArithmeticError("Use binary128 COLLIER")
    real = np.ctypeslib.ndpointer(float,flags='C_CONTIGUOUS')
    lib.box.argtypes = [real,real,real,np.ctypeslib.ndpointer(complex,shape=(2,5,5,5,5),flags='C_CONTIGUOUS')]
    lib.box.restype = ct.c_int

    @lru_cache(maxsize=256)
    def moments(key,inv,masses):
        shifts = np.array(key,float)
        result = np.empty((2,5,5,5,5),complex)
        code = lib.box(shifts,np.array(inv,float),np.square(masses),result)
        if code or not np.isfinite(result).all():
            raise ArithmeticError(("D tensor failure",code,inv,masses))
        # Only rank four has a UV pole, with tensor coefficient 1/24.
        np.testing.assert_allclose([result[0,0,0,0,0],result[0,1,1,1,1],
                                    result[0,1,1,2,2]],[0.,1/8,-1/24],atol=1.e-16)
        return result

    return moments


def dot(u,v):
    return (u*metric)@v.T


class Event:
    def __init__(self,pair,energy,z):
        self.name = ''.join(pair)
        self.energy,self.z = energy,z
        self.particles = ('G','G',*pair)
        self.sq = tuple(mass[n]**2 for n in self.particles)
        s = energy**2
        E = (s+self.sq[2]-self.sq[3])/(2*energy)
        k = sqrt(E*E-self.sq[2])
        x = sqrt(1-z*z)
        n = np.array([x,0.,z])
        u,v = np.eye(4)[1:3]
        t = np.array([0.,z,0.,-x])
        # All momenta incoming. Outgoing linear polarization vectors are real.
        self.P = np.array([[energy/2,0.,0.,energy/2],[energy/2,0.,0.,-energy/2],
                           [-E,*(-k*n)],[E-energy,*(k*n)]])
        self.labels,self.spin = [],[]
        for j,name in enumerate(self.particles):
            if name=='h':
                axes = {'h':np.zeros(4)}
            else:
                axes = {'x':u,'y':v} if j<2 else {'t':t,'y':v}
                if self.sq[j]:
                    direction = n if j==2 else -n
                    axes['L'] = np.array([k,*(-self.P[j,0]*direction)])/mass[name]
                else:
                    axes['q'] = self.P[j]/abs(self.P[j,0])
            self.labels.append(tuple(axes))
            self.spin.append(np.array(list(axes.values())))
        self.shape = tuple(map(len,self.spin))

    def loop(self,tensor,order,m):
        P = self.P[list(order)]
        shifts = np.cumsum(P,axis=0)
        shifts[-1] = 0.
        q = tuple(tuple(k) for k in shifts[:3])
        A,B = shifts[1],P[1]+P[2]
        inv = (*[self.sq[j] for j in order],dot(A,A),dot(B,B))
        return shifts,tensor(q,inv,(m[3],m[0],m[1],m[2]))


def flow(particles):
    """Determine flavors after each vertex along the closed quark arrow."""
    if 'W+' not in particles:
        for f in quarks:
            yield [f]*4
        return
    for up,down in doublets:
        f = up if particles.index('W+')<particles.index('W-') else down
        out = []
        for name in particles:
            if name=='W+':
                f = down
            if name=='W-':
                f = up
            out.append(f)
        yield out


def charges(name,f):
    t = .5 if f in 'uct' else -.5
    q = t+1./6
    if name=='G':
        return (1.,1.)
    if name=='A':
        return (e*q,e*q)
    if name=='Z':
        return (e*(t-q*sw*sw)/(sw*cw),-e*q*sw/cw)
    if name=='h':
        return (quarks[f]/vev,)*2
    return (e/(sw*sqrt(2)),0.)


def link(polarizations,scalar,offset,mass,entry,exit):
    """Affine numerator of one vertex followed by a chiral quark link."""
    action = identity[None] if scalar else np.einsum("pi,iab->pab",polarizations,adj if entry else sigma)
    poly = np.zeros((5,2,2),complex)
    if (entry^scalar)==exit:
        poly[1:] = sigma if exit else adj
        poly[0] = np.einsum("i,iab->ab",offset,poly[1:])
    else:
        poly[0] = mass*identity
    return np.einsum("iac,pcb->piab",poly,action)


def trace(links,moments):
    """Multiply two adjacent pairs of 2x2 polynomials and close the trace."""
    A,B,C,D = links
    left = np.einsum("bjrc,aics->abrsij",B,A).reshape(-1,25)
    right = np.einsum("dlsb,ckbr->cdrskl",D,C)
    right = right.reshape(-1,25)
    first = left@moments.reshape(2,25,25)
    shape = [len(f) for f in links]
    first = first.reshape(2,shape[0]*shape[1],4*25)
    right = right.reshape(shape[2]*shape[3],4*25)
    return (first@right.T).reshape((2,*shape))


def local(particles,pol):
    """D derivative of the continued rank-four angular trace, per chirality."""
    shape = tuple(map(len,pol))
    def pair(a,b):
        dims = [1]*4
        dims[a],dims[b] = shape[a],shape[b]
        return dot(pol[a],pol[b]).reshape(dims)

    n = particles.count('h')
    if not n:
        derivative = 4*(3*pair(0,1)*pair(2,3)-5*pair(0,2)*pair(1,3)+3*pair(0,3)*pair(1,2))
    elif n==2:
        a,b = [j for j,x in enumerate(particles) if x!='h']
        derivative = (20 if b-a==2 else -16)*pair(a,b)
    else:
        return 0.
    return -derivative/12


def polygon(event,tensor,order):
    """Both chiralities and every mass insertion, with no on-shell internal rule."""
    pol = [event.spin[j] for j in order]
    species = [event.particles[j] for j in order]
    result = np.zeros((2,*map(len,pol)),complex)
    angular = local(species,pol)
    for flavors in flow(species):
        m = tuple(quarks[f] for f in flavors)
        shifts,moments = event.loop(tensor,order,m)
        c = [charges(name,f) for name,f in zip(species,flavors)]
        links = [{(a,b):link(pol[j],x=='h',shifts[j],m[j],a,b)
                  for a,b in product(range(2),repeat=2)}
                 for j,x in enumerate(species)]
        for states in product(range(2),repeat=4):
            coeff = np.prod([c[j][a] for j,a in enumerate(states)])
            if not coeff:
                continue
            path = list(zip(states,states[1:]+states[:1]))
            term = trace([L[k] for L,k in zip(links,path)],moments)
            if all((a^(x=='h'))==b for (a,b),x in zip(path,species)):
                term[1] += angular
            result += coeff*term
    return -coupling*TR*np.transpose(result,[0,*[order.index(j)+1 for j in range(4)]])


@lru_cache(None)
def trilinear(energy):
    mp.mp.dps = 48
    s = mp.mpf(energy)**2
    H = Z = 0.
    for up,down in doublets:
        S1,A1 = leptons.loop(s,mp.mpf(quarks[up]))
        S2,A2 = leptons.loop(s,mp.mpf(quarks[down]))
        H += S1+S2
        Z += (A1-A2)/2
    return (4*TR*coupling*energy**2*complex(H)/vev,
            4j*energy*TR*coupling*mz*complex(Z)/vev)


def triangles(r):
    H,V = np.zeros((2,*r.shape),complex)
    if r.name in ('AA','AZ','Ah'):
        return H,V
    scalar,axial = trilinear(r.energy)
    if r.name=='Zh':
        V[0,1,:,0] = -2/vev*axial*r.spin[2][:,0]
        V[1,0] = -V[0,1]
    else:
        if r.name=='hh':
            k = 3*mh*mh/vev
        else:
            k = -2*r.sq[2]*dot(r.spin[2],r.spin[3])/vev
        H[0,0] = H[1,1] = scalar*k/(r.energy**2-mh*mh)
    return H,V


def helicity(r,table):
    """Circular basis of the external comparison, including longitudinal and scalar."""
    values = table
    labels = []
    for j,axes in enumerate(r.labels):
        if axes==('h',):
            labels.append([0])
            continue
        matrix = np.zeros((3,3),complex)
        for k,spin in enumerate((-1,1)):
            matrix[k,:2] = np.array([-spin,1j*(-1,1,1,-1)[j]])/sqrt(2)
        matrix[2,2] = 1.
        hs = [-2,2,0] if 'L' in axes else [-2,2]
        labels.append(hs)
        values = np.moveaxis(np.tensordot(matrix[:len(hs)],values,axes=(1,j)),0,j)
    return labels,values


def evaluate(event,tensor,rotate):
    def orders():
        for tail in permutations((1,2,3)):
            order = (0,*tail)
            yield order[1:]+order[:1] if rotate else order

    diagrams = [polygon(event,tensor,order) for order in orders()]
    uv,finite = sum(diagrams)
    scale = max(np.max(np.abs(row[1])) for row in diagrams)
    ward = max(np.abs(np.take(finite,axis.index('q'),axis=k)).max()
               for k,axis in enumerate(event.labels) if 'q' in axis)
    H,Z = triangles(event)
    total = finite+H+Z
    reversal = 0.
    if event.name=='Ah':
        reversal = max(np.amax(np.abs(diagrams[j]+diagrams[k])) for j,k in enumerate((5,3,4)))
    return finite,H,Z,total,(np.max(np.abs(uv))/scale,ward/scale,reversal/scale,scale)


def check_trace():
    """Derive the extra-dimensional local terms from the two-component trace."""
    def pairings(word):
        if not word:
            yield 2,[]
            return
        for j in range(1,len(word)):
            for sign,pairs in pairings(word[1:j]+word[j+1:]):
                yield (-1)**(j+1)*sign,[(word[0],word[j]),*pairs]

    def derivative(word):
        values = {}
        for sign,pairs in pairings(word):
            n = pairs.count(('k','k'))
            if not n:
                continue
            rest = [sorted(p) for p in pairs if 'k' not in p]
            if n==1:
                rest.append(sorted(a for p in pairs if 'k' in p for a in p if a!='k'))
            key = ''.join(''.join(v) for v in sorted(rest))
            values[key] = values.get(key,0)+sign*(10 if n==2 else 1)
        return values

    # Trace basis is one chirality after dropping terms odd in the spin
    # tensor. Those local terms cancel in the gluon interchange.
    if (derivative('akbkckdk')!={'abcd':12,'acbd':-20,'adbc':12}
            or derivative('akbkkk')!={'ab':-16}
            or derivative('akkbkk')!={'ab':20}
            or derivative('akkkbk')!={'ab':-16}):
        raise ArithmeticError("Rank-four angular projection failed")


def generate(library,folder):
    check_trace()
    tensor = integral_library(library)
    rows,circular,errors = [],[],[]
    for pair,(energy,z) in product(pairs,grid):
        r = Event(pair,energy,z)
        box,H,Z,total,test = evaluate(r,tensor,False)
        repeat,_,_,_,other = evaluate(r,tensor,True)
        scale = test[-1]
        routing = np.max(np.abs(box-repeat))/scale
        checks = [*test[:-1],*other[:-1],routing]
        errors.append(checks)
        print(r.name,r.energy,"UV, Ward, reversal and rerouting",*checks,flush=True)
        if not np.isfinite(checks).all() or max(checks)>1.e-9:
            raise ArithmeticError("Failed controls")
        for spins in product(*r.labels):
            if 'q' in spins:
                continue
            index = tuple(ax.index(h) for ax,h in zip(r.labels,spins))
            coeffs = [v[index] for v in (box,H,Z,total)]
            if not np.isfinite(coeffs).all():
                raise ArithmeticError("Nonfinite helicity")
            rows.append([r.name,energy,z,mz,*spins,*[value for u in coeffs for value in (u.real,u.imag)]])
        helicities,states = helicity(r,total)
        for idx in np.ndindex(states.shape):
            h = [s[j] for s,j in zip(helicities,idx)]
            u = states[idx]
            circular.append([r.name,energy,z,mz,*h,u.real,u.imag,8*abs(u)**2])
    for name,keys,data in (("reference","p1 p2 p3 p4 box_re box_im h_re h_im z_re z_im re im",rows),
                           ("circular","h1 h2 h3 h4 re im square",circular)):
        if len(data)!=408:
            raise ValueError(("Missing rows",name,len(data)))
        with (folder/(name+".csv")).open("w") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(("pair energy cosine mu "+keys).split())
            writer.writerows(data)
    print(len(rows),"linear amplitudes and circular projections. Worst controls",np.max(errors,axis=0))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.library,args.output)
