#!/usr/bin/env python3
"""Born-supported ZZ and Zh to one neutrino pair, background Feynman gauge."""
import argparse
import csv
from functools import lru_cache
from itertools import product,permutations
from math import sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"charged-decay-reference"))
import charged as ch
# The two older reference modules use different files named bosons.py.
sys.modules.pop("bosons",None)
import neutrinos as nu

nb,b = nu.nb,nu.b
e,mw,mz,mh,v = nu.e,nu.mw,nu.mz,nu.mh,nu.v
gn,gw,C = nu.gn,nu.gw,nu.factor
z,h = mz**2,mh**2
mp,ew = ch.mp,ch.ew
one = np.eye(4)


def as_array(x):
    return np.array([complex(x.uv),complex(x.finite)])


def neutral_link(legs,group,K):
    """Neutral quantum Z, Goldstone, scalar and ghost in a neutral background."""
    current = legs[group[0]]
    size = np.prod([len(legs[k].pol) for k in group])
    R = np.zeros((size,5,7,7),complex)
    types = "".join(sorted(legs[i].field for i in group))
    def mix(a):
        R[:,0,:4,5] = 2*gn*mz*a
        R[:,0,5,:4] = -2*gn*mz*a*b.metric
    if types in ("h","hh"):
        R[:,0] = np.diag([2*z]*4+[2*z+h,3*h,2*z])/v**len(types)
        if types=="h":
            R[:,0,4,:4] = 2j*gn*current.p*b.metric
            R[:,0,:4,4] = -2j*gn*current.p
    elif types=="Z":
        mix(current.pol)
        D = b.dot(current.pol,np.vstack([2*K+current.p,2*np.eye(4)]))
        R[:,:,4,5],R[:,:,5,4] = 1j*gn*D,-1j*gn*D
    elif types=="ZZ":
        ab = b.dot(current.pol,legs[group[1]].pol)
        R[:,0,4,4] = R[:,0,5,5] = -2*gn**2*ab.ravel()
    elif types=="Zh":
        Z = next(legs[i] for i in group if legs[i].field=="Z")
        mix(Z.pol/v)
    else:
        raise ValueError(types)
    return R


def trace(moments,legs,groups,charged,rotate=False):
    """Evaluate every quantum species allowed between successive insertions."""
    n = len(groups)
    order = tuple(i for gp in groups for i in gp)
    shape = tuple(len(legs[i].pol) for i in order)
    result = np.zeros((2,*shape),complex)
    p,inv = zip(*(nb.group_legs(legs,gp) for gp in groups))
    if len(legs)==3 and n==2:
        # Keep the complementary external pole invariant exact in the
        # polynomial continuation used by the independent hZZ check.
        inv = tuple(legs[gp[0]].inv if len(gp)==1 else legs[next(i for i in range(3) if i not in gp)].inv for gp in groups)
    S = np.roll(np.cumsum(p,axis=0),1,axis=0)
    S[0] = 0.
    j = n-1 if rotate and n>1 else 0
    callback = nb.charged_link if charged else neutral_link
    links = [callback(legs,gp,k-S[j]).astype(complex) for gp,k in zip(groups,S)]
    # Pure Z (W) spin surplus has the same couplings as a single ghost.
    links[-1][:,:,-1,-1] *= -2
    choices = {mw:np.arange(6)} if charged else {mz:np.array([0,1,2,3,4,6]),mh:np.array([5])}
    for masses in product(choices,repeat=n):
        arrays = [np.take(np.take(links[i],choices[masses[(i+1)%n]],axis=-2),
                          choices[masses[i]],axis=-1) for i in range(n)]
        if any(not a.any() for a in arrays):
            continue
        if n==1:
            m = masses[0]**2
            tad = m*np.array([1.,1+np.log(z/m)])
            val = np.einsum("aii,j->ja",arrays[0][:,0],tad)
            if masses[0]!=mh:
                val[1] += arrays[0][:,0,-1,-1]*m
        else:
            _,I = moments.opened(tuple(map(tuple,S)),inv,masses,rotate)
            if n==2:
                I = I[:,:,:,0]
            val = nb.loop_trace(arrays,I)
            if mh not in masses:
                val[1] += nb.loop_trace([T[:,:, -1:, -1:] for T in arrays],I)[0]
        result += val.reshape(2,*shape)
    return C*(1 if charged else .5)*result.transpose([0,*[order.index(i)+1 for i in range(len(order))]])


def closed(part,s):
    model = ch.common(1)[0]
    s = mp.mpf(s)
    result = ew.Terms()
    for name,(m,q,t) in ch.species.items():
        K,a = ch.colors[name]*ew.C,m*m
        B = model.bubble(s,a,a).value if a else ew.Terms(1,0,2+mp.log(model.mu2/s)+1j*mp.pi)
        if part=="Z":
            vector = (t/2-q*ew.sw**2)/(ew.sw*ew.cw)
            axial = t/(2*ew.sw*ew.cw)
            L = model.log(a) if a else ew.Terms()
            result += (vector**2+axial**2)*4*K*ew.e**2/3*((s+2*a)*B-2*a*L-s/3)
            result -= 2*K*ew.z*a*B/ew.vev**2
        else:
            result -= 2*K*a/ew.vev**2*(2*model.A(a)+(4*a-s)*B)
    return as_array(result)


@lru_cache(None)
def self_energy(moments,part,s,rotate=False):
    axis = np.array([one[1 if part=="Z" else 0]])
    legs = [nb.Leg(part,sign*sqrt(s)*one[0],s,axis) for sign in (1,-1)]
    value = np.zeros(2,complex)
    for blocks,charged in product((((0,),(1,)),((0,1),)),(True,False)):
        value += trace(moments,legs,blocks,charged,rotate)[:,0,0]
    return value+closed(part,s)


@lru_cache(None)
def shifts(moments):
    # Physical charge and angle shifts are gauge independent. The external
    # residues and each mass shift come from the background two-point functions.
    ct = ch.common(1)[1]
    coupling = as_array(ct["de_over_e"]-ct["ds_over_s"]-ct["dc_over_c"]).real
    def derivative(part,s):
        def finite(step):
            delta = step*s
            coeff = np.array([-1,9,-45,45,-9,1])/(60*delta)
            row = np.array([self_energy(moments,part,s+k*delta).real for k in (-3,-2,-1,1,2,3)])
            return -(coeff@row)
        a,b = finite(.002),finite(.001)
        np.testing.assert_allclose(a,b,atol=3.e-12,rtol=1.e-11)
        return b
    return coupling,self_energy(moments,"Z",z).real,derivative("Z",z),derivative("h",h)


@lru_cache(None)
def neutrino_shift(moments,f,rotate):
    p = np.array([1.,0.,0.,1.])
    return sum(nu.line(moments,(),q,p,p,0.,0.,rotate) for q in (f,"nu"))[:,0,0].real/2


def decay(moments,f,rotate):
    event = nu.Event("AA",mz,.6)
    g,_,wave,_ = shifts(moments)
    X = nb.Leg("Z",event.p-event.r,z,one)
    total = np.zeros((2,4),complex)
    for q in (f,"nu"):
        total += event.contract(nu.line(moments,[X],q,event.p,event.r,0.,0.,rotate))
    born = event.contract(nu.uncorrected_Z(X))
    projection = total@born.conj()/np.vdot(born,born)
    return projection+neutrino_shift(moments,f,rotate)+g+wave/2


def hzz_vertex(moments,legs,rotate):
    terms = sum(nb.fermion_trace(moments,legs,o) for o in nb.cyclic(legs,rotate))
    # Replace the single-photon parity-even local term by the hZZ trace.
    # Per chirality the two equal-chirality mass positions carry +2
    # together, and the opposite-chirality position carries -1.
    local = sum(nb.color[f]*(m*m/v)*1.5*(nb.charges("Z",f)[0]-nb.charges("Z",f)[1])**2
                for f,m in nb.masses.items())
    terms[1] -= 2*C*local*b.dot(legs[0].pol,legs[2].pol)[:,None,:]
    for groups in nb.partitions(legs,False):
        for charged in (True,False):
            terms += trace(moments,legs,groups,charged,rotate)
    return terms


@lru_cache(None)
def hzz_source(moments,event,rotate):
    """Conserved current end of the hZZ vertex, including both chiral couplings."""
    q,s = event.p-event.r,event.E**2
    final = nb.Leg("Z",-q,s,one)
    terms = hzz_vertex(moments,(*event.legs,final),rotate)
    current = event.contract(gn*b.sigma)*b.metric
    return -np.einsum("zijb,b->zij",terms,current)/(s-z)


def annihilate(moments,event,f,rotate):
    rows = list(nu.one_loop(moments,event,f,rotate))
    g,dz,ZZ,HH = shifts(moments)
    ext = neutrino_shift(moments,f,rotate)
    p,r = event.p,event.r
    q,s = p-r,event.E**2
    if event.name=="ZZ":
        born = np.zeros(event.shape,complex)
        for i,j in permutations(range(2)):
            a,c = event.legs[i],event.legs[j]
            k = r+a.p
            t = b.dot(k,k)
            link = nu.sigma(k,True)/t
            A,B = nu.uncorrected_Z(a),nu.uncorrected_Z(c)
            def product_of_lines(L):
                raw = event.contract(-np.einsum("bik,...km,amj->...abij",B,L,A))
                return raw.swapaxes(-1,-2) if i else raw
            born += product_of_lines(link)
            self_correction = sum(nu.line(moments,(),species,k,k,t,t,rotate) for species in (f,"nu"))
            rows.append(product_of_lines(link@self_correction@link))
        # The scalar three-point function vanishes for two massless neutrinos.
        leg = nb.Leg("h",q,s,np.ones((1,4)))
        a,c = event.legs
        scalar = event.contract(sum(nu.line(moments,[leg],species,p,r,0.,0.,rotate)
                                    for species in (f,"nu")))
        rows.append(2*z/v*b.dot(a.pol,c.pol)*scalar[:,:,None]/(s-h))
        shift = 2*g+ZZ+ext
    elif event.name=="Zh":
        a = event.legs[0]
        weight = -2*z/(v*(s-z))
        born = weight*event.contract(nu.uncorrected_Z(a))[:,None]
        rows[-1] = hzz_source(moments,event,rotate)
        # Both ends of the corrected massless-neutrino current are on shell.
        leg = nb.Leg("Z",q,s,a.pol)
        V = sum(nu.line(moments,[leg],species,p,r,0.,0.,rotate) for species in (f,"nu"))
        rows.append(weight*event.contract(V)[:,:,None])
        rows.append(-(self_energy(moments,"Z",s,rotate)-dz)[:,None,None]*born/(s-z))
        shift = 2*g+dz/(2*z)+(ZZ+HH)/2+ext
    else:
        raise ValueError(event.name)
    rows.append(shift[:,None,None]*born)
    return born,np.array(rows)


def hzz_check(moments):
    """Continue only the Cartesian tensor components, at fixed pole invariants."""
    E = mh/2
    unit = sqrt(z-E*E)
    grid = np.array([-1.,-.6,-.2,.2,.6,1.])
    rows = []
    for x in grid:
        k = x*unit
        p,r = E*one[0]+k*one[1],E*one[0]-k*one[1]
        a,c = (k*one[0]+E*one[1])/mz,(k*one[0]-E*one[1])/mz
        legs = (nb.Leg("Z",p,z,np.array([a,one[2]])),nb.Leg("h",-p-r,h,np.array([one[0]])),
                nb.Leg("Z",r,z,np.array([c,one[2]])))
        values = hzz_vertex(moments,legs,False)
        rows.append(values[:,[0,1],0,[0,1]])
    # At most three momentum slots and two polarization slots.
    powers = np.arange(6)
    weights = np.linalg.solve(grid[None,:]**powers[:,None],1j**powers)
    vertex = np.einsum("a,ajk->jk",weights,rows)
    g,dz,ZZ,HH = shifts(moments)
    tree = np.array([(h-2*z)/v,-2*z/v])
    total = vertex+(dz/(2*z)+g+ZZ+HH/2)[:,None]*tree
    with (here.parent/"closed-hvv-reference"/"reference.csv").open() as stream:
        target = {r["spin"]:complex(float(r["re"]),float(r["im"])) for r in csv.DictReader(stream)
                  if r["vector"]=="Z" and r["sector"]=="full" and float(r["mu"])<1.5*mz}
    error = max(abs(total[0]).max(),abs(total[1]-[target["LL"],target["TT"]]).max())/np.linalg.norm(tree)
    print("hZZ comparison",total,target,error,flush=True)
    if error>2.e-12:
        raise ArithmeticError("hZZ comparison failed")


def generate(folder,output):
    moments = nu.Integrals(folder)
    hzz_check(moments)
    linear,circular,errors = [],[],[]
    with (here.parent/"neutral-massive-reference"/"reference.csv").open() as stream:
        target = {r["channel"]:complex(float(r["re"]),float(r["im"])) for r in csv.DictReader(stream)
                  if float(r["mu"])<1.5*mz}
    for f in nu.leptons:
        value = decay(moments,f,False)
        residual = max(abs(value[0]),abs(value[1]-target["n"+f]),abs(value-decay(moments,f,True)).max())
        print(f,"on-shell Z decay check",residual,flush=True)
        if residual>2.e-12:
            raise ArithmeticError("Independent gauge check failed")
    for name,(E,x) in product(("ZZ","Zh"),b.grid):
        event = nu.Event(name,E,x)
        for f in nu.leptons:
            B,rows = annihilate(moments,event,f,False)
            _,rot = annihilate(moments,event,f,True)
            uv,M = rows.sum(axis=0)
            norm = np.linalg.norm(B)
            checks = [abs(uv).max()/norm,abs(rows-rot).max()/norm]
            errors.append(checks)
            N = np.prod([len(a) for a in event.labels])
            print(name,f,E,"checks",*checks,"avg",norm**2/N,2*np.vdot(B,M)/N,flush=True)
            if checks[0]>1.e-9:
                print("uv parts",rows[:,0,0,0],"born",B[0,0],flush=True)
            for spins in product(*event.labels):
                if "q" in spins:
                    continue
                idx = tuple(a.index(h0) for a,h0 in zip(event.labels,spins))
                t,m = B[idx],M[idx]
                linear.append([name,"n"+f,E,x,mz,*spins,-1,1,t.real,t.imag,m.real,m.imag])
            labels,values = b.helicity(event,M)
            _,tree = b.helicity(event,B)
            for idx in np.ndindex(values.shape):
                hh = [a[j] for a,j in zip(labels,idx)]
                t,m = tree[idx],values[idx]
                circular.append([name,"n"+f,E,x,mz,*hh,-1,1,t.real,t.imag,m.real,m.imag])
    print(len(linear),"projections. Worst UV and rerouting",np.max(errors,axis=0))
    if len(linear)!=108 or len(circular)!=108 or not np.isfinite(errors).all() or np.max(errors)>1.e-9:
        raise ArithmeticError("Failed controls")
    for name,keys,data in (("born","p1 p2",linear),("born-circular","h1 h2",circular)):
        with (output/(name+".csv")).open("w") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(("process field energy cosine mu "+keys+" h3 h4 born_re born_im re im").split())
            writer.writerows(data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
