#!/usr/bin/env python3
"""Model 1 gluon and electroweak beams to quarks, independent Feynman references."""
import argparse
import csv
from functools import lru_cache
from itertools import product
from math import acosh,pi,sqrt,log
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"four-gluon-reference"))
sys.path.insert(0,str(here.parent/"charged-current-boson-reference"))
import four as gg
import currents as weak

m,b,vectors,nb,nu = weak.m,weak.b,weak.vectors,weak.nb,weak.nu
T,adj,TR,CA,CF,g = gg.T,gg.adj,gg.TR,gg.CA,4./3,gg.g
mz,w,mw,e,v,C = weak.mz,weak.w,weak.mw,weak.e,weak.v,weak.C
species,step = weak.species,weak.step
empty,times,compose,pair_legs = m.empty,m.times,m.compose,m.pair_legs
quarks = tuple("udcsbt")
channels = (("G","A"),("G","Z"),("G","h"),("W+","G"),("W-","G"),("G","G"))
single = np.eye(1)
metric = b.metric
one = np.eye(4)


def full_color():
    ab = T[:,None]@T[None,:]
    return np.stack((ab,ab.swapaxes(0,1),np.eye(8)[:,:,None,None]*np.eye(3)),axis=-1)


two = full_color()
gram = np.real_if_close(two.reshape(-1,3).conj().T@two.reshape(-1,3))
dual = np.linalg.pinv(two.reshape(-1,3))


def factor(A,t):
    return np.einsum("z...,k->zk...",A,np.asarray(t))


def promoted(val):
    return np.concatenate([val,np.zeros_like(val[:1])])


def d4(t):
    return np.r_[t,0.]


class Event:
    def __init__(self,pair,field,E,x):
        if pair[0]=="G":
            proxy = ("A",pair[1] if pair[1]!="G" else "A")
            base = m.Event("".join(proxy),E,x,field)
            self.__dict__.update(base.__dict__)
            self.a = self.d = field
            self.reverse = False
            self.mass = self.other = species[field][0]
        else:
            base = weak.Event((pair[0],"A"),field,E,x)
            self.__dict__.update(base.__dict__)
        self.name = "".join(pair)
        self.legs = [leg._replace(field=kind) for leg,kind in zip(self.legs,pair)]
        self.two = self.name=="GG"
        self.colors = 3 if self.two else 1

    def contract(self,A):
        return weak.Event.contract(self,A)


def action(leg,flavor):
    if leg.field!="G":
        return weak.action(leg,flavor)
    V = empty(len(leg.pol))
    for j in (0,1):
        V[:,j,j] = g*m.spinor(leg.pol,j)
    return V


def flow(leg):
    return 0 if leg.field=="G" else vectors.charge[vectors.index[leg.field]]


def f_chain(legs,path,route,offset,U):
    result = empty(1,5)
    for i,j in product((0,1),repeat=2):
        result[0,:,i,j] = nu.right_edge(offset,species[path[0]][0],j,i)
    for k,j in enumerate(route,1):
        V = action(legs[j],path[k])
        edge = empty(5)
        for l,r in product((0,1),repeat=2):
            edge[:,l,r] = nu.right_edge(offset+U[k],species[path[k]][0],r,l)
        X = compose(edge[None],V[:,None])
        result = compose(X[None,:,None],result[:,None,:,None]).reshape(len(result)*len(V),-1,2,2,2,2)
    return result


def paths(legs,ff,bb,a,d,qcd):
    if qcd:
        if any(legs[i].field!="G" for block in bb for i in block):
            return
    elif any(legs[i].field=="G" for block in bb for i in block):
        return
    # The electroweak path selector sees a neutral field at each
    # gluon insertion on the fermion. Its actual coupling is applied later.
    proxy = [l._replace(field="A") if l.field=="G" else l for l in legs]
    if not qcd:
        if any(l.field.startswith("W") for l in proxy):
            yield from weak.paths(proxy,ff,bb,a,d,qcd)
        else:
            for j in range(5):
                f = step(d,-vectors.charge[j])
                if not f:
                    continue
                if bb:
                    if j in (0,1):
                        yield [f]*(1+len(ff)),[j,j]
                    elif j in (2,4):
                        for b0 in (2,4):
                            yield [f]*(1+len(ff)),[j,b0]
                else:
                    yield [f]*(1+len(ff)),[j]
        return
    fs = [d]
    for k in ff:
        f = step(fs[-1],flow(legs[k]))
        if f is None:
            return
        fs.append(f)
    if fs[-1]==a:
        yield fs,[3]*(1+len(bb))


def gluons(legs,bb,V,offset,commutator):
    data = []
    for j,gp in enumerate(bb):
        T,_ = gg.orbital(legs,gp,V[j]-offset,commutator)
        T[:,1:] *= -1
        data.append(T*g**len(gp))
    if len(data)==2:
        return np.einsum("ajlc,bick->bajilk",data[1],data[0])
    if data:
        return data[0]
    return one


@lru_cache(None)
def color(line,groups,n,qcd,commutator):
    if n<2:
        if not qcd:
            return (1.,)
        return (g*g*(CA/2 if groups else CF-CA/2 if line else CF),)
    if not qcd:
        return (1.,0.,0.) if line==(1,0) else (0.,1.,0.)
    data = np.zeros_like(two[...,0])
    for i,j in product(range(8),repeat=2):
        a = np.array([[i,j]])
        spin = np.eye(3)
        for k in line:
            spin = T[a[0,k]]@spin
        path = np.eye(8)
        for gp in groups:
            path = gg.color(gp,adj,a,commutator)[0]@path
        data[i,j] = np.einsum("mij,jk,nkl,mn->il",T,spin,T,path)
    value = dual@data.ravel()
    np.testing.assert_allclose(two@value,data,atol=1.e-14)
    return tuple(g*g*np.real_if_close(value))


def proper(moments,legs,a,d,p,r,p2,r2,rotate,qcd):
    n = len(legs)
    G = sum(l.field=="G" for l in legs)
    result = empty(4,3 if G==2 else 1,*[len(h.pol) for h in legs])
    for ff,bb in nu.configurations(legs):
        nf,nv = len(ff),len(bb)
        U,V = [np.zeros(4)],[r]
        for j in ff:
            U.append(U[-1]+legs[j].p)
        for block in bb:
            V.append(V[-1]+nb.group_legs(legs,block)[0])
        shifts = tuple(tuple(x) for x in U+[-h for h in reversed(V)])
        ext = (*[legs[j].inv for j in ff],p2,*[nb.group_legs(legs,t)[1] for t in reversed(bb)],r2)
        for fs,bs in paths(legs,ff,bb,a,d,qcd):
            A,B = weak.endpoint(a,bs[-1],True,qcd),weak.endpoint(d,bs[0],False,qcd)
            if not A.any() or not B.any():
                continue
            masses = (*[species[f][0] for f in fs],*[vectors.M[j] for j in reversed(bs)])
            K,table = moments.moments(shifts,ext,masses,rotate)
            I = table[(slice(None),*(slice(None),)*(1+nf+nv),0)]
            offset = K[0]
            P = f_chain(legs,fs,ff,offset,U)
            for extra in range(2 if qcd and nv==1 and len(bb[0])==2 else 1):
                boson = (gluons(legs,bb,V,offset,extra) if qcd
                         else weak.b_chain(legs,bb,bs,offset,V))
                if not boson.any():
                    continue
                kernel = np.tensordot(I,boson,axes=(tuple(range(nf+2,nf+2+nv)),tuple(range(nv,2*nv))))
                Q = kernel.reshape(4,5**(nf+1),-1,len(A),len(B))
                def contract(Q):
                    return np.einsum("macik,ujyml,xjcdkp,ldbpr->uxyabir",A,Q,P,B,optimize=True)
                value = contract(Q)
                if n<2:
                    vector = ((np.arange(len(A))[:,None]<4)&(np.arange(len(B))[None,:]<4)
                              &(bs[-1]!=4)&(bs[0]!=4))
                    if nf==0:
                        mask = vector.astype(float)
                    else:
                        mask = 1.+vector
                        if legs[0].field=="h":
                            mask *= .5
                    local = contract(Q[:1]*mask)[0]
                    if n==0:
                        local[...,0,1,:,:] *= .5
                        local[...,1,0,:,:] *= .5
                    value[1] -= local
                labels = [*ff,*[j for t in bb for j in t]]
                dims = [len(legs[j].pol) for j in labels]
                value = value.reshape(4,*dims,2,2,2,2)
                value = value.transpose([0,*[labels.index(j)+1 for j in range(n)],*range(n+1,n+5)])
                line = tuple(k for k in ff if legs[k].field=="G")
                result += factor(value,color(line,bb,G,qcd,extra))
    return C*result

def vertex(moments,ew,leg,a,d,p,r,p2,r2,rotate,qcd):
    A = proper(moments,[leg],a,d,p,r,p2,r2,rotate,qcd)[:,0]
    if leg.field!="G":
        A += promoted(weak.countervertex(ew,leg,a,qcd))
    return A


def chains(moments,ew,event,legs,rotate,qcd,tree_only):
    p,r,a,d = event.p,event.r,event.a,event.d
    p2,r2 = event.mass**2,event.other**2
    tree = empty(event.colors,*event.shape)
    loop = empty(4,event.colors,*event.shape)
    dx = empty(event.colors,*event.shape)
    if not tree_only:
        loop -= proper(moments,legs,a,d,p,r,p2,r2,rotate,qcd)
    for i,j in ((0,1),(1,0)):
        first,last = legs[i],legs[j]
        f = step(d,flow(first))
        if f is None or step(f,flow(last))!=a:
            continue
        k = r+first.p
        s,M = b.dot(k,k),species[f][0]
        S = m.inverse(k,M)
        A,B = action(first,f),action(last,a)
        def order(X):
            return X.swapaxes(-5,-6) if i else X
        def mass_shift(H):
            return pair_legs(B,compose(compose(S,compose(H,S))[...,None,:,:,:,:],A))
        born = order(pair_legs(B,compose(S,A)))
        col = j if event.two else 0
        tree[col] -= born
        if tree_only:
            continue
        H = empty()
        H[0,1] = H[1,0] = M*b.identity
        X = vertex(moments,ew,first,f,d,k,r,s,r2,rotate,qcd)
        Y = vertex(moments,ew,last,a,f,p,k,p2,s,rotate,qcd)
        T = proper(moments,[],f,f,k,k,s,s,rotate,qcd)[:,0]+times(d4(weak.fermion_shifts(ew,f,qcd)[0]),H)
        loop[:,col] -= order(pair_legs(Y,compose(S,A))+pair_legs(B,compose(S,X))+mass_shift(T))
        if not qcd:
            if f=="t":
                dx[col] -= order(mass_shift(H))
            if (first.field=="h" and f=="t") or (last.field=="h" and a=="t"):
                dx[col] -= born
    return tree,loop,dx


def triangle(moments,legs,rotate):
    total = np.zeros((4,*[len(l.pol) for l in legs]),complex)
    for order in nb.cyclic(legs,False):
        groups = tuple((i,) for i in order)
        pol = [legs[i].pol for i in order]
        fields = [legs[i].field for i in order]
        for f,M in b.quarks.items():
            K,I = moments(legs,groups,(M,)*3,rotate)
            shifts = np.roll(K,-1,axis=0)
            c = [((g,g) if j=="G" else nb.charges(j,f)) for j in fields]
            links = [{(a,d):b.link(P,x=="h",k,M,a,d) for a,d in product((0,1),repeat=2)}
                     for P,x,k in zip(pol,fields,shifts)]
            for bits in product(range(2),repeat=3):
                weight = TR*np.prod([q[i] for q,i in zip(c,bits)])
                path = list(zip(bits,bits[1:]+bits[:1]))
                term = gg.product_trace([A[x] for A,x in zip(links,path)],I)
                factors = [j for j,(a,d) in enumerate(path) if (a^(fields[j]=="h"))==d]
                if len(factors)==3:
                    term[1] -= term[0]
                elif len(factors)==2:
                    pivot = next(j for j in factors if (j-1)%3 in factors)
                    term[1] -= (.5 if fields[pivot]=="h" else 1.)*term[0]
                total -= C*weight*gg.transpose(term,groups)
    return total


@lru_cache(80)
def sources(moments,name,E,rotate):
    pair = ("G",name[1])
    legs = Event(pair,"u",E,0.).legs
    q = one[0]*E
    s = E**2
    virtual = nb.Leg("G",-q,s,one)
    if name=="GG":
        # The color i f^{abc} T^c of the cubic vertex is the commutator.
        X = gg.three(*legs,virtual)/1j
        Y = gg.proper(moments,(*legs,virtual),rotate)[:,0]/1j
        Y -= times(gg.propagator(moments,s,rotate)/s,X)
        return X,Y,[(triangle(moments,(*legs,virtual._replace(field=t,pol=one[:1] if t=="h" else one)),rotate),t)
                    for t in ("A","Z","h")]
    return triangle(moments,(*legs,virtual),rotate)


def annihilation(moments,ew,event,rotate,qcd):
    tree = empty(event.colors,*event.shape)
    loop = empty(4,event.colors,*event.shape)
    if event.name.startswith("W"):
        return tree,loop
    p,r,a,d = event.p,event.r,event.a,event.d
    p2,r2 = event.mass**2,event.other**2
    q = event.E*one[0]
    s = event.E**2
    current = nb.Leg("G",q,s,one)
    P = np.diag(metric)/s
    def join(A,S,V):
        return -np.einsum("...abi,ij,...jkmno->...abkmno",A,S,V)
    V = action(current,a)
    if not event.two:
        if qcd:
            loop[:,0] += join(sources(moments,event.name,event.E,rotate),P,V)
        return tree,loop
    X,Y,triangles = sources(moments,event.name,event.E,rotate)
    J = vertex(moments,ew,current,a,d,p,r,p2,r2,rotate,qcd)
    B = join(X,P,V)
    tree[0],tree[1] = B,-B
    L = join(X,P,J)
    if qcd:
        L += join(Y,P,V)
    else:
        for H,t in triangles:
            R = action(current._replace(field=t,pol=one[:1] if t=="h" else one),a)
            loop[:,2] += join(H,vectors.transition(q,s,t),R)
    loop[:,0],loop[:,1] = L,-L
    return tree,loop


def evaluate(moments,ew,event,rotate=False,qcd=False):
    legs = event.legs
    t = vectors.wave(ew)
    A,X,df = chains(moments,ew,event,legs,rotate,qcd,False)
    B,Y = annihilation(moments,ew,event,rotate,qcd)
    T = A+B
    L,R = weak.fermion_shifts(ew,event.a,qcd)[1:]
    M,N = weak.fermion_shifts(ew,event.d,qcd)[1:]
    V = X+Y+promoted(weak.endpoint_wave(T,L,R,M,N))
    transfer,top = np.zeros_like(T),np.zeros_like(T)
    if qcd:
        logs = sum(log(mz**2/(M*M)) for M in b.quarks.values())
        ext = gg.scale*np.array([0.,-2*TR*logs/3,-gg.beta_g/2,0.])
        V += times((1+int(event.two))*ext,T)
    else:
        for i,k in enumerate(legs):
            if k.field=="G":
                continue
            V += times(d4(t[k.field[0].upper()*2])/2,T)
            if k.field=="Z":
                copy = list(legs)
                copy[i] = k._replace(field="A")
                F = chains(moments,ew,event,copy,rotate,qcd,True)[0]
                V += times(d4(t["az"]),F)
        d,delta = weak.top_phase()
        def top_wave(data):
            A,B = data[1:]
            return weak.endpoint_wave(T,*[1j*x*(k=="t") for k in (event.a,event.d) for x in (A,B)])[0]
        transfer = top_wave(delta)
        top = top_wave(d)+1j*d[0]*df
    return tuple(event.contract(value) for value in (T,V,transfer,top))


def helicity(event,M):
    return np.array([b.helicity(event,X)[1] for X in M])


def ward(event,V):
    return max([0.,*[abs(np.take(V,y.index("q"),axis=i+1)).max() for i,y in enumerate(event.labels) if "q" in y]])


def average(event,B,V):
    G = (gram if event.two else np.array([[4.]]))/(64 if event.two else 8)
    H = helicity(event,B)
    T = H.reshape(event.colors,-1)
    spins = np.prod(H.shape[1:3])
    def avg(V):
        return 2*np.vdot(T,G@helicity(event,V).reshape(event.colors,-1))/spins
    return np.vdot(T,G@T).real/spins,avg(V[3]),avg(V[2]),avg(gg.convert(V)),avg(V[1])

@lru_cache(None)
def color_dipole(i,j):
    # Columns are the two ordered traces and the singlet. Project only
    # after acting on the full color tensor at both selected legs.
    charges = [adj,adj,T,-T.transpose(0,2,1)]
    tensor = np.einsum("aim,ajn->ijmn",charges[i],charges[j])
    X = np.moveaxis(two,(i,j),(0,1))
    Y = np.moveaxis(np.tensordot(tensor,X,axes=2),(0,1),(i,j))
    w = dual@Y.reshape(-1,3)
    np.testing.assert_allclose(two@w,Y,atol=2.e-14)
    return np.real_if_close(w)


def soft(event,tree,qcd):
    if not qcd:
        return weak.soft(event,False)*tree,np.zeros_like(tree)
    n = 1+int(event.two)
    single = -(2*CF+n*gg.beta_g/2)*tree
    for j,(p,f) in enumerate(((event.p,event.a),(-event.r,event.d))):
        for i,leg in enumerate(event.legs):
            if leg.field!="G":
                continue
            D = color_dipole(i,2+j) if n==2 else np.array([[-CA/2]])
            logarithm = log(species[f][0]*mz/(2*b.dot(leg.p,p)))
            single += 2*logarithm*np.einsum("ij,j...->i...",D,tree)
    D = color_dipole(2,3) if n==2 else np.array([[CA/2-CF]])
    r = -b.dot(event.p,event.r)/(event.mass*event.other)
    single -= 2*(acosh(r)-1j*pi)/sqrt(1-1/r**2)*np.einsum("ij,j...->i...",D,tree)
    if n==2:
        single += 2*(log(mz**2/event.E**2)+1j*pi)*np.einsum("ij,j...->i...",color_dipole(0,1),tree)
    return single*gg.scale,-CA*n*gg.scale*tree


def amplitudes(event,B,V,sector,rows,labels):
    for key in np.ndindex(B.shape):
        i = key[0]
        axes = [leg[j] for leg,j in zip(labels,key[1:3])]
        if "q" in axes:
            continue
        values = [B[key],V[3][key],V[2][key],gg.convert(V)[key],V[1][key]]
        h3,h4 = [2*k-1 for k in key[3:]]
        rows.append([event.name,event.field,event.E,event.z,mz,*axes,h3,h4,sector,i+1,
                     *[s for val in values for s in (val.real,val.imag)]])


def cp_check(data):
    positive = {}
    worst = 0.
    for process,f,E,x,mu,h1,h2,h3,h4,sector,color,*values in data:
        if process=="W+G":
            positive[(f,E,h1,h2,h3,h4,sector)] = np.array(values)
        if process=="W-G":
            expected = positive[(f.lower(),E,-h1,-h2,-h3,-h4,sector)]
            phase = (-1 if h1 else 1)*h3*h4
            worst = max(worst,np.max(abs(np.array(values)-phase*expected)))
    return worst


def inspect(moments,ew,event,qcd,alternate=True):
    B,V,U,D = evaluate(moments,ew,event,False,qcd)
    N = np.linalg.norm(helicity(event,B))
    single,double = soft(event,B,qcd)
    error = 0.
    if alternate:
        _,other,_,_ = evaluate(moments,ew,event,True,qcd)
        error = abs(V-other).max()
    dispersive = abs((helicity(event,B).conj()*helicity(event,D)).real).max()/N
    controls = np.array([abs(V[0]).max(),abs(V[2]-single).max(),abs(V[3]-double).max(),ward(event,B),
                         ward(event,V[1]+D),dispersive,error])/N
    return (B,V,U,D),controls,N

def generate(folder,output):
    ew = vectors.Integrals(folder)
    moments = gg.Integrals(folder)
    gg.normalization(moments)
    regular,spin,averaged,physical,physical_c,top,ward_rows,errors = [],[],[],[],[],[],[],[]
    for pair in channels:
        for E0,x in b.grid:
            for f in ("uct" if pair[0].startswith("W") else quarks):
                E = 400. if f=="t" and pair[0]=="G" and E0==300. else E0
                event = Event(pair,f,E,x)
                for sector in ("ew","qcd"):
                    (B,V,U,D),checks,N = inspect(moments,ew,event,sector=="qcd")
                    print(event.name,event.field,E,sector,*checks,flush=True)
                    if not np.isfinite(checks).all() or np.max(checks)>1.e-8:
                        raise ArithmeticError("Consistency failure")
                    errors.append(checks)
                    labels = b.helicity(event,B[0])[0]
                    H = helicity(event,B)
                    R = np.array([helicity(event,val) for val in V])
                    amplitudes(event,B,V,sector,regular,event.labels)
                    amplitudes(event,H,R,sector,spin,labels)
                    value,*parts = average(event,B,V)
                    averaged.append([event.name,event.field,E,x,mz,sector,value,*[a for t in parts for a in (t.real,t.imag)]])
                    if f=="t" and sector=="ew":
                        other = V.copy()
                        other[1] += U
                        amplitudes(event,B,other,sector,physical,event.labels)
                        amplitudes(event,H,np.array([helicity(event,z) for z in other]),sector,physical_c,labels)
                        other[1] = V[1]+D
                        amplitudes(event,H,np.array([helicity(event,z) for z in other]),sector,top,labels)
                        ward_rows.append([event.name,event.field,E,x,mz,ward(event,V[1])/N,checks[4],checks[5]])
    cp = cp_check(spin)
    size = list(map(len,(regular,spin,averaged,physical,physical_c,top,ward_rows)))
    print("rows",size,"CP",cp,"maxima",np.max(errors,axis=0))
    if size!=[4320,4320,180,432,432,432,18] or cp>1.e-9:
        raise ArithmeticError("Coverage or CP failure")
    suffix = " ir2_re ir2_im ir_re ir_im re im raw_re raw_im"
    axes = " h3 h4 sector color born_re born_im"+suffix
    for data,name,extra in ((regular,"reference","p1 p2"+axes),(spin,"circular","h1 h2"+axes),
                            (averaged,"averaged","sector born"+suffix),
                            (physical,"physical-top","p1 p2"+axes),(physical_c,"physical-top-circular","h1 h2"+axes),
                            (top,"complex-top","h1 h2"+axes),
                            (ward_rows,"ward","real_prescription complex_prescription real_interference_change")):
        with (output/(name+".csv")).open("w") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(("process field energy cosine mu "+extra).split())
            writer.writerows(data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
