#!/usr/bin/env python3
"""Signed Feynman validation of identical and charged neutrino exchanges."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product
from math import acosh, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"neutral-pair-reference"))
import pairs as direct
sys.modules.pop('weak',None)
sys.path.insert(0,str(here.parent/'charged-decay-reference'))
import weak

ch, ref, ww, ew = direct.ch, direct.ref, direct.ww, direct.ew
lower, mp = direct.lower, ch.mp


class Scattering:
    def __init__(self, beam, field, energy, cosine, scale):
        self.beam, self.field = beam, field
        self.energy, self.cosine, self.scale = energy, cosine, scale
        m = ch.species64(field)[0]
        a = ch.species64(beam)[0]
        self.mass = m+a
        self.initial, self.anti = ref.external(energy/2,a,1.)
        self.out, self.antiout = ref.external(energy/2,m,cosine)
        E = energy/2
        p = sqrt(E*E-m*m)
        self.p1 = np.array([E,0.,0.,sqrt(E*E-a*a)])
        self.p2 = self.p1*ww.metric
        self.p3 = np.array([E,p*sqrt(1-cosine*cosine),0.,p*cosine])
        self.p4 = self.p3*ww.metric
        self.P = self.p1-self.p3
        self.t = -self.P@self.P
        self.s = energy**2
        self.u = 2*(m*m+a*a)-self.s-self.t


def integrals(path, scale):
    tensor = lower.tensors(path,ww.z*scale*scale)
    lib = ct.CDLL(str(path.resolve()))
    lib.pole.argtypes = [ct.c_double]
    lib.pole.restype = None

    real = np.ctypeslib.ndpointer(float,flags="C_CONTIGUOUS")
    lib.moments.argtypes = [ct.c_int,real,real,real,np.ctypeslib.ndpointer(complex,shape=(2,5,5),flags="C_CONTIGUOUS")]
    lib.moments.restype = ct.c_int

    def integral(shifts,inv,masses):
        values = np.empty((2,5,5),complex)
        status = lib.moments(len(masses),np.array(shifts,float),np.array(inv,float),
                             np.square(np.array(masses,float)),values)
        if status or not np.isfinite(values).all():
            raise ArithmeticError(f"Moment failure {status} for {inv}, {masses}")
        return values

    def moments(shifts,inv,masses):
        I = integral(shifts,inv,masses)
        ir = np.zeros_like(I[1])
        if 0. in masses:
            lib.pole(1.)
            try:
                ir = integral(shifts,inv,masses)[1]-I[1]
            finally:
                lib.pole(0.)
        return np.stack([*I,ir])
    return tensor,moments


def exchanges(event):
    # Start at the incoming neutrino and follow its arrow to the
    # outgoing fermion. Direct means k meets the incident antineutrino.
    if ch.species64(event.beam)[0]:
        # Follow the charged beam into a neutrino. The two boson
        # attachments on the line have the opposite order.
        partner = event.mass
        for name in ("Z","h","A"):
            yield name,"W",True,partner,partner
        yield "Z","W",False,partner,0.
        yield "W","Z",True,0.,0.
        yield "W","Z",False,0.,partner
        return
    partner = ch.species64(ch.partners[event.beam])[0]
    if event.mass:
        for name in ("Z","h","A"):
            yield "W",name,True,partner,partner
        yield "W","Z",False,partner,0.
        yield "Z","W",True,0.,0.
        yield "Z","W",False,0.,partner
    else:
        for near in (True,False):
            yield "Z","Z",near,0.,0.
        yield "W","W",True,partner,partner


def crossed_boxes(tensor,event,reverse=False):
    r = event
    P, p1 = r.P, r.p1
    m,Q,T = ch.species64(r.field)
    n,R,U0 = ch.species64(r.beam)
    d,h = m*m,n*n
    result = np.zeros((3,2,2,2,2),complex)

    def spins(name):
        return list(enumerate(ww.metric)) if name=="A" else lower.polarizations(name)

    for X,Y,near,mi,mf in exchanges(event):
        target, sign = (-r.p2,1) if near else (r.p4,-1)
        c,f = (d,h) if near else (h,d)
        x,y = sqrt(ww.masses[X]),sqrt(ww.masses[Y])
        # Reverse k to P-k for a second integral with permuted masses.
        first,last = h,d
        shift1,shift2,flow = p1,target,-1
        if reverse:
            first,last,c,f = last,first,f,c
            x,y = y,x
            shift1,shift2,flow = p1-P,target-P,1
        ri,rf = flow*shift1,flow*shift2
        moments = [
            tensor([-P,rf], [r.t,c,f], [x,y,mf]),
            tensor([-P,ri], [r.t,last,first], [x,y,mi]),
            tensor([-P], [r.t], [x,y]),
            tensor([ri,-P,rf],[first,last,c,f,r.t,r.s if near else r.u],[x,mi,y,mf])]
        for (i,a),(j,b) in product(spins(X),spins(Y)):
            U,V = ((X,i),(Y,j)) if near else ((Y,j),(X,i))
            right = lower.endpoint((X,i),r.initial,p1,-1,n,mi,n,R,U0)
            left = lower.endpoint((Y,j),r.out,r.p3,-1,m,m,mi,Q,T)
            row = lower.endpoint(U,r.anti,r.p2,1,n,n,mf,R,U0)
            col = lower.endpoint(V,r.antiout,r.p4,1,m,mf,m,Q,T)
            # Crossing reverses the momentum contracted into a longitudinal
            # endpoint on each of the two crossed external spinors.
            if j=="q":
                left *= -1
            if U[1]=="q":
                row *= -1
            hi,qi = lower.shifted(lower.divide(left,right,mi),shift1,flow)
            hf,qf = lower.shifted(lower.divide(row,col,mf),sign*shift2,sign*flow)
            for I,(A,B) in zip(moments,((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                result += a*b*np.einsum("aki,vab,bjl->vijkl",A,I,B)
    return ww.C*result


@lru_cache(None)
def neutral_shift(t,scale):
    # The spacelike massless bubble has no discontinuity.
    u,ct = ch.common(scale)

    def closed(s):
        value = ew.Terms()
        for name,(m,Q,t3) in ch.species.items():
            a,n = m*m,ch.colors[name]
            gv = (t3/2-Q*ew.sw**2)/(ew.sw*ew.cw)
            ga = t3/(2*ew.sw*ew.cw)
            B = u.bubble(s,a,a).value if a else ew.Terms(1,0,2+mp.log(u.mu2/abs(s)))
            A = u.log(a) if a else ew.Terms()
            vector = n*ew.e**2*ew.C*4/3*((s+2*a)*B-2*a*A-s/3)
            value += (gv**2+ga**2)*vector-2*n*ew.C*ew.z*a*B/ew.vev**2
        return value
    dm = closed(ew.z)
    dm = ew.Terms(dm.uv,dm.ir,mp.re(dm.finite))
    shift = 2*(ct["de_over_e"]-ct["ds_over_s"]-ct["dc_over_c"])
    shift -= (u.sigma("ZZ",t)+closed(t)-ct["dM2_Z"]-dm)/(t-ew.z)
    return ch.ct_array(shift)


def neutral(tensor,event,box):
    # A massless neutrino has a single chiral form factor. Evaluate
    # the elastic current in the Breit frame with both energies positive.
    t,n,scale = event.t,event.beam,event.scale
    E = sqrt(-t)/2
    states = [(ref.external(E,0.,z)[0],np.array([E,0.,0.,z*E])) for z in (-1,1)]
    basis = ch.b.axes(1.,False)
    ext,partner = map(ch.species64,(n,ch.partners[n]))
    B = ch.currents("Z",ext,states,basis)[0]

    def spacelike(shifts,inv,masses):
        return tensor(shifts,[0.,t,0.],masses)

    V = ch.two_bosons(spacelike,"Z",2*E,ext,partner,states,basis,False)
    for X in ("W","Z"):
        V += ch.two_fermions(spacelike,"Z",2*E,X,ext,partner if X=="W" else ext,states,basis)
    ratio = V[:,2,0,0]/B[2,0,0]
    np.testing.assert_allclose(V,ratio[:,None,None,None]*B,atol=1.e-11)
    ratio += direct.shifts(n,scale)[0]

    def current(row,column):
        return np.array([ref.paired(row,ref.vertex("Z",i,0.,0.,0.,.5)(*column)) for i in range(4)])
    X = current(event.out,event.initial)
    Y = current(event.anti,event.antiout)
    tree = np.einsum("aki,ajl,a->ijkl",X,Y,ww.metric)/(t-ww.z)
    delta = 2*ratio + neutral_shift(t,scale)
    return tree,box+delta[:,None,None,None,None]*tree

@lru_cache(None)
def longitudinal(kind):
    """Integrate the two vertices contracted with the transfer momentum."""
    import sympy as sp
    K,L,a,b,s,D,x = sp.symbols("K L a b s D x")
    if kind=="VH":
        poly = 1-(L-K-s)**2/(4*s*a)
    else:
        r = (K+L-s)/2
        poly = ((D-2)*(L-K)**2+K*K+L*L-2*r*r-(L/a+(K/b if kind=="VV" else 0))*(K*L-r*r))/s

    def cancel(expr,u,w):
        # Integrate x^n with one denominator present, x being the
        # inverse canceled denominator. The second moment includes 1/D.
        coeff = sp.Poly(expr,x)
        shift = u+s-w
        return coeff.nth(1)+shift*coeff.nth(2)+(shift**2+4*s*u/D)*coeff.nth(3)

    coefficients = [poly.subs({K:a,L:b}),cancel(poly.subs({K:a,L:b+x}),a,b),
                    cancel(poly.subs({K:a+x,L:b}),b,a)]
    return sp.lambdify((s,a,b),[y.subs(D,4) for y in coefficients]+
                       [-2*sp.diff(y,D).subs(D,4) for y in coefficients],"mpmath")


def bosonic_L(u,t):
    def loop(name,a,b):
        X,Y,Z,U,V,W = longitudinal(name)(t,a,b)
        B = u.bubble(t,a,b).value
        return X*B+Y*u.A(a)+Z*u.A(b)+(U+V*a+W*b)

    w,z,h = ew.w,ew.z,ew.h
    def quartic(a):
        return 9*u.A(a)/4-15*a/8
    value = (quartic(w)+ew.cw**2*(quartic(z)-loop("VV",w,z))+w*loop("VH",w,h)+u.A(h)/4)/ew.sw**2
    return u.prefactor*(value-loop("VA",w,mp.mpf(0)))


@lru_cache(None)
def propagator(t,scale):
    u,ct = ch.common(scale)
    t = mp.mpf(t)
    transverse = u.sigma("WW",t)
    parallel = bosonic_L(u,t)
    for up,down,_,_ in ch.doublets:
        a,b = (ch.species[j][0]**2 for j in (up,down))
        weight = ch.colors[up]*ew.C*(ew.e/ew.sw)**2

        def density(x):
            value = (1-x)*a+x*b
            product = t*x*(1-x)
            return ((2*product-value)-1j*value)*mp.log(u.mu2/(value-product))

        integral = mp.quad(density,[0,1])
        transverse += weight*ew.Terms(t/3-(a+b)/2,0,integral.real)
        parallel += weight*ew.Terms(-(a+b)/2,0,integral.imag)
    close = 0
    for sign in (True,False):
        c = ch.closed(scale,sign)
        delta = 2*ew.w*(c["dv_over_v"]-c["ds_over_s"]+c["de_over_e"])
        close += ew.Terms(delta,0,0) if sign else ew.Terms(0,0,delta)
    dm = ct["dM2_W"]+close
    return ch.ct_array(transverse-dm),ch.ct_array(parallel-dm)


class Frame:
    """Orthonormal basis of the elastic vertex, with its two transverse axes."""
    def __init__(self,p,q):
        spatial = p-q
        e1 = spatial/sqrt(-ww.dot(spatial,spatial))
        time = p + ww.dot(p,e1)*e1
        e0 = time/sqrt(ww.dot(time,time))
        if e0[0]<0:
            e0 = -e0
        y = np.array([0.,0.,1.,0.])
        x = np.array([0.,e1[3],0.,-e1[1]])
        x -= ww.dot(x,e0)*e0
        x /= sqrt(-ww.dot(x,x))
        self.vectors = np.array([e0,e1,x,y])
        np.testing.assert_allclose(self.vectors@ww.G@self.vectors.T,ww.G,atol=1.e-13)

    def to_frame(self,p):
        x = ww.G@self.vectors@ww.G@p
        np.testing.assert_allclose(x[2:],0.,atol=1.e-12)
        x[2:] = 0.
        return x

    def to_global(self,amplitude):
        return np.einsum("ij,...jab->...iab",ww.G@self.vectors.T@ww.G,amplitude)


def triangle_fermions(tensor,t,left,right,pair,frame):
    """Neutral Z joining two fermions, projected before the W exchange."""
    p,q = [frame.to_frame(v) for _,v in pair]
    m,M = left[0],right[0]
    I = tensor([-p,-q],[m*m,t,M*M],[ww.z,m*m,M*M])
    basis = frame.vectors
    source = basis.T.reshape(4,2,2)
    terms = [(ref.vertex("W",i,m,M,*left[1:]),source[i],0) for i in range(4)]

    def links(state,ext):
        k = np.vstack([np.zeros(4),sqrt(-t)*basis])
        line = np.array([[ch.v.raw_ends(point,"Z",i,ext,ext,state) for point in k] for i in range(4)])
        line[:,1:] = (line[:,1:]-line[:,:1])/sqrt(-t)
        return np.einsum("ij,jabcd->iabcd",basis,line)

    raw = ch.v.contracted(links(pair[0],left),links(pair[1],right),terms)[0].reshape(4,5,4,5,2,2,4)
    result = np.zeros((2,3,4,2,2),complex)
    for axis in (2,3):
        slots = [0,1,2,axis+1]
        block = raw[:,slots][:,:,:,slots]
        for full in (False,True):
            spin = ww.projector(ww.polynomial(axis),"Z",full)
            poly = np.einsum("iajbuvh,cdij->abcdhuv",block,spin)
            result[int(full),:2] += ww.average(I,poly,4,axis,full)
    result[1,1] -= result[0,0]
    return ww.C*result[1]

def triangle_bosons(tensor,t,left,right,pair,frame,X,Y):
    """Project each vector with the boosted axes, leaving scalar slots alone."""
    p,q = [frame.to_frame(v) for _,v in pair]
    internal = right if X=="W" else left
    m,f,M = left[0],internal[0],right[0]
    scalar,light = "h" in (X,Y),"A" in (X,Y)
    if (light or scalar) and not f:
        return 0.
    I = tensor([-p,-q],[m*m,t,M*M],[f*f,ww.masses[X],ww.masses[Y]])
    line = weak.boson_ends(X,Y,left,right,internal,pair,np.eye(4))
    B = frame.vectors
    affine = np.eye(5)
    affine[1:,1:] = B
    line = np.einsum("pi,qj,rk,ijkab->pqrab",affine,B if X!="h" else np.eye(4),
                     B if Y!="h" else np.eye(4),line,optimize=True)
    result = np.zeros((3,4,2,2),complex)
    for axis in (2,3):
        k = ww.polynomial(axis)
        x,y = -k,k.copy()
        x[0],y[0] = p,-q
        z = -x-y
        L = line[[0,1,2,axis+1]]
        P,Q = ww.projector(x,X,True),ww.projector(y,Y,True)
        if scalar:
            T = np.zeros((4,4,4,4))
            if X=="h":
                T[0,0] = -ww.g*weak.mw*ww.G
            else:
                T[0,:,0] = -ww.g*weak.mw*ww.G
        else:
            coupling = (ww.e if light else ww.g*ww.cw)*(left[1]-right[1])
            if X=="W":
                coupling *= -1
            trace = coupling*np.einsum("ij,ak->aijk",ww.G,(x-y)*ww.metric)
            T = trace+coupling*(np.einsum("jk,ai->aijk",ww.G,(y-z)*ww.metric)
                               +np.einsum("ki,aj->aijk",ww.G,(z-x)*ww.metric))
        raw = np.einsum("aijuv,bcim,dejn,fmnh->abcdefhuv",L,P,Q,T,optimize=True)
        value = ww.average(I,raw,6,axis,True)
        if not scalar:
            change = -L
            change[0] += .5*line[0]
            closed = np.einsum("aijuv,im,jn,fmnh->afhuv",change,ww.G,ww.G,trace)
            weight = I[(0,*ww.radial(2)[0])]*ww.radial(2)[1]/2
            value[1] += np.einsum("af,afhuv->huv",weight,closed)
        result[:2] += value
    return ww.C*result


def charged_vertex(tensor,t,first,second,pair,rotate=False):
    frame = Frame(pair[0][1],pair[1][1])
    if rotate:
        frame.vectors[2:] = np.array([[.6,.8],[-.8,.6]])@frame.vectors[2:]
    left,right = ch.species64(first),ch.species64(second)
    B = np.array([pair[0][0][0].T.conj()@ww.matrix(axis)@pair[1][0][0]
                  for axis in np.eye(4)])*ww.gw
    V = triangle_fermions(tensor,t,left,right,pair,frame)
    for name in ("Z","A","h"):
        for X,Y in (("W",name),(name,"W")):
            V += triangle_bosons(tensor,t,left,right,pair,frame,X,Y)
    V = frame.to_global(V)
    if not rotate:
        second_V = charged_vertex(tensor,t,first,second,pair,True)[1]
        np.testing.assert_allclose(V,second_V,atol=2.e-10,rtol=2.e-12)
    return B,V


def charged_exchange(tensor,event,box):
    e,t,P = event,event.t,event.P
    n,f = e.beam,e.field
    X,dX = charged_vertex(tensor,t,f,n,[(e.out,e.p3),(e.initial,e.p1)])
    Y,dY = charged_vertex(tensor,t,n,f,[(e.anti,-e.p2),(e.antiout,-e.p4)])

    def split(A,B):
        bare = np.einsum("...aki,...ajl,a->...ijkl",A,B,ww.metric)
        L = np.einsum("...aki,...bjl,a,b->...ijkl",A,B,P,P)/t
        return bare-L,L

    def pair(T,L):
        return T/(t-ww.w)-L/ww.w

    T,L = split(X,Y)
    B = pair(T,L)
    V = box+pair(*split(dX,Y))+pair(*split(X,dY))
    ct = ch.common(e.scale)[1]
    delta = 2*(ct["de_over_e"]-ct["ds_over_s"])+weak.residue(n,e.scale,False)+weak.residue(f,e.scale,False)
    V += ch.ct_array(delta)[:,None,None,None,None]*B
    dT,dL = propagator(t,e.scale)
    V -= dT[:,None,None,None,None]*T/(t-ww.w)**2+dL[:,None,None,None,None]*L/ww.w**2
    return B,V


def generate(folder, path, charged):
    rows, residuals, previous = [], [], {}
    for scale in (1,2):
        tensor,moments = integrals(folder/"ew-weak-lower-reference.so",scale)
        points = []
        for n in direct.neutrinos:
            f = ch.partners[n] if charged else n
            for E,x in direct.grid:
                event = Scattering(n,f,E,x,scale)
                ordinary = direct.boxes(tensor,n,f,E,x)
                crossed = crossed_boxes(moments,event)
                alternate = crossed_boxes(moments,event,True)
                np.testing.assert_allclose(crossed,alternate,atol=1.e-12,rtol=1.e-11)
                points.append((event,ordinary,crossed))
        library = folder/"ew-ww-current-reference.so"
        tensor = ww.tensors(library)
        if scale!=1:
            lib = ct.CDLL(str(library.resolve()))
            lib.start.argtypes = [ct.c_double]
            lib.start.restype = ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ArithmeticError("Expected binary128 COLLIER")
        for r,sbox,tbox in points:
            n,f,E,x = r.beam,r.field,r.energy,r.cosine
            incoming = direct.current(tensor,n,0,E,x,scale)
            outgoing = direct.current(tensor,f,1,E,x,scale)
            Bs,Vs = direct.feynman_sum(incoming,outgoing,sbox,E,scale)
            Bt,Vt = (charged_exchange if charged else neutral)(tensor,r,tbox)
            if not charged:
                np.testing.assert_allclose(Bt*(r.t-ww.z),-Bs*(r.s-ww.z),atol=1.e-10)
            B = Bs-Bt
            uv,finite,ir = Vs-Vt
            norm = np.linalg.norm(B)
            if not norm or not np.isfinite([B,uv,finite,ir]).all():
                raise ValueError("Invalid amplitude")
            off = np.ones(B.shape,bool)
            if charged:
                off[0,1] = False
                y = E*E/(2*r.mass**2)-1
                soft = 2*ww.C*ww.e**2*((acosh(y)-1j*pi)/sqrt(1-1/y**2)-1)
            else:
                off[0,1,0,1] = False
                soft = 0.
            inactive = max(abs(A[off]).max() for A in [B,uv,ir,finite])
            key = n,E
            change = 0. if scale==1 else abs(finite-previous[key]-log(4)*ir).max()
            previous[key] = finite
            errors = np.array([abs(B.imag).max(),abs(uv).max(),abs(ir-soft*B).max(),inactive,change])/norm
            print(n,f,E,scale,B[0,1,0,1],finite[0,1,0,1],errors,flush=True)
            residuals.append(errors)
            for idx in np.ndindex(B.shape):
                if off[idx]:
                    continue
                rows.append([n,f,E,x,scale*sqrt(ww.z),*(2*i-1 for i in idx),B[idx].real,
                             ir[idx].real,ir[idx].imag,finite[idx].real,finite[idx].imag])
    errors = np.max(residuals,axis=0)
    print(len(rows),"signed spins, largest relative phase, UV, soft, forbidden and scale residuals",*errors)
    if len(rows)!=(48 if charged else 12) or not np.isfinite(errors).all() or max(errors)>1.e-10:
        raise ArithmeticError("Failed virtual controls")
    with path.open("w") as stream:
        table = csv.writer(stream,lineterminator="\n")
        table.writerow("beam field energy cosine mu h1 h2 h3 h4 born ir_re ir_im re im".split())
        table.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--charged",action="store_true")
    args = parser.parse_args()
    generate(args.folder,args.output,args.charged)
