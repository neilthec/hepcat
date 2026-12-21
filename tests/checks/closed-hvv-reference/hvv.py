#!/usr/bin/env python3
"""Independent on-shell Feynman check of hZZ and hWW below vector-pair threshold."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product
from math import acos, log, pi, sqrt, tan
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent/"charged-decay-reference"))
import charged as ch
sys.path.insert(0, str(here.parent/"ew-ww-outgoing-reference"))
sys.modules.pop("reference",None)
sys.path.insert(0, str(here.parent/"ew-ww-reference"))
import outgoing as out
import reference as ref

ww, ew = ch.ww, ch.ew
H, v, C = ww.h, ww.vev, ww.C


def integrals(path, scale):
    lib = ct.CDLL(str(path.resolve()))
    lib.start.argtypes = [ct.c_double]
    lib.start.restype = ct.c_int
    if lib.start(ww.z*scale**2) != 113:
        raise RuntimeError("Expected a binary128 integral library")
    array = np.ctypeslib.ndpointer
    real = array(float, flags="C_CONTIGUOUS")
    lib.moments.argtypes = [ct.c_int, array(complex, flags="C_CONTIGUOUS"), real, real,
                            array(complex, shape=(2,7,7,7), flags="C_CONTIGUOUS")]
    lib.moments.restype = ct.c_int
    lib.pole.argtypes = [ct.c_double]
    lib.pole.restype = None

    def tensor(shifts, inv, sq, ir=0):
        lib.pole(ir)
        m = np.empty((2,7,7,7),complex)
        code = lib.moments(len(sq), np.array(shifts,complex), np.array(inv,float), np.array(sq,float), m)
        if code or not np.isfinite(m).all():
            raise ArithmeticError(f"COLLIER failure {code} at {inv}, squared masses {sq}")
        if len(sq)==3:
            np.testing.assert_allclose(m[0,2,0,0], .25, atol=1.e-14)
            np.testing.assert_allclose(m[0,0,2,0], -.25, atol=1.e-14)
        else:
            np.testing.assert_allclose(m[0,0,0,0], 1., atol=1.e-14)
        return m
    return tensor


def frame(a, D, reverse):
    """The analytic dual retains k, without complex conjugation."""
    E = sqrt(H)/2
    k = (1-2*int(reverse))*1j*sqrt(a-E*E)
    t, p, x, y = np.eye(D)[:4]
    q, r = E*t+k*p, E*t-k*p
    xl,yl = (k*t+E*p)/sqrt(a),(k*t-E*p)/sqrt(a)
    # LL, xx, Lx, xL, xy and yx. Rotations fix the remaining entries.
    X = np.stack([xl,x,xl,x,x,y])
    Y = np.stack([yl,x,x,yl,y,x])
    metric = np.array([1.]+[-1.]*(D-1))
    np.testing.assert_allclose((X*metric)@q, 0., atol=1.e-13)
    np.testing.assert_allclose((Y*metric)@r, 0., atol=1.e-13)
    np.testing.assert_allclose(np.sum(X*Y*metric,axis=1), [H/(2*a)-1,-1,0,0,0,0], atol=1.e-13)
    return q,r,X,Y,metric


def cycles(V):
    if V=="W":
        for _,i,links,factor in out.cycles("h"):
            yield i,links,factor
    else:
        for j in ("+","-"):
            yield None,[j,j,j],1
        yield None,["Z","h","h"],1
        yield None,["h","Z","Z"],1
        yield 0,["-","-"],1
        yield 0,["h","h"],.5
        for i in (1,2):
            yield i,["h","Z"],1


def numerator(V, i, links, edges, axis, D, reverse):
    """Trace the internal vector and scalar products before taking tensor moments."""
    q,r,X,Y,metric = frame(ww.masses[V],D,reverse)
    labels = ["h","-","+"] if V=="W" else ["h","Z","Z"]
    external = [np.zeros_like(X),X,Y]
    momenta = []
    for shift in edges:
        k = np.eye(D,dtype=complex)[[0,0,1,axis]]
        k[0,:4] = shift
        momenta.append(k)
    P = [out.projector(x,p,metric,True) for x,p in zip(links,momenta)]

    def cubic(index,left,right):
        kind = [labels[index],out.opposite[links[left]],links[right]]
        L,R = momenta[left],momenta[right]
        np.testing.assert_allclose((L-R)[0],[-q-r,q,r][index],atol=1.e-13)
        return out.cubic(kind,(L-R,-L,R),external[index],metric)

    if i is None:
        chain = [P[0], cubic(2,0,2), P[2], cubic(0,2,1), P[1], cubic(1,1,0)]
        sign = -1
    else:
        j,l = (n for n in range(3) if n!=i)
        kind = [labels[j],labels[l],out.opposite[links[0]],links[1]]
        quartic = out.quartic(kind,external[j],external[l],metric)
        if kind.count("h")==2 and kind.count("Z")==2:
            # Replace the hhWW coupling in the W helper by hhZZ.
            quartic[out.zero] *= ww.z/ww.w
        chain = [P[0],quartic,P[1],cubic(i,1,0)]
        sign = 1
    M = chain[0]
    for N in chain[1:]:
        M = out.multiply(M,N)
    result = {}
    for (t,p,a),value in M.items():
        if a%2:
            continue
        c = sign*np.trace(value,axis1=-2,axis2=-1)
        if t+p+a>6:
            np.testing.assert_allclose(c*sqrt(H)**(t+p+a),0.,atol=1.e-5)
        else:
            result[t,p,a] = c
    return result


def moments(tensor, edges, inv, masses, alternate, soft=False):
    if alternate:
        edges = [u-edges[-1] for u in edges]
        shifts = edges[:-1]
        inv = inv[-1:]+inv[:-1]
        masses = masses[-1:]+masses[:-1]
    else:
        shifts = edges[1:]
    I = tensor(shifts,inv,masses)
    ir = tensor(shifts,inv,masses,1)[1]-I[1] if soft else np.zeros_like(I[1])
    return edges,np.stack([*I,ir])


def bosons(tensor, V, alternate):
    a = ww.masses[V]
    q,r = frame(a,4,alternate)[:2]
    total = np.zeros((3,6),complex)
    for i,links,sym in cycles(V):
        if i is None:
            shifts, inv = [q,-r], [a,H,a]
        else:
            shifts, inv = [[-q-r,q,r][i]], [[H,a,a][i]]
        masses = [out.mass2[j] for j in links]
        edges,I = moments(tensor,[np.zeros(4),*shifts],inv,masses,alternate,"A" in links)
        for axis in (2,3):
            four, five = (numerator(V,i,links,edges,axis,D,alternate) for D in (4,5))
            for ix,A in four.items():
                n = ix[2]//2
                weight = (1.,2.,8/3,16/5)[n]/2
                # D-dimensional angular measure and one closed vector trace.
                derivative = (1 if axis==2 else -1)-(0.,1.,1.5,11/6)[n]
                J = sym*weight*I[(slice(None),*ix)]
                total += J[:,None]*A
                total[1] += J[0]*(derivative*A-2*(five[ix]-A))
    np.testing.assert_allclose(C*total[:,2:],0.,atol=1.e-12)
    return C*total[:,:2]


def fermion_cycles(V):
    for name in ch.species:
        m,Q,t = ch.species64(name)
        if not m:
            continue
        if V=="Z":
            L, R = ww.g/ww.cw*(t-Q*ww.sw**2), -ww.g/ww.cw*Q*ww.sw**2
            for swap in (False,True):
                yield swap,m,m,(L,R),ch.colors[name]
        else:
            partner = ch.species64(ch.partners[name])[0]
            yield t>0,m,partner,(ww.g/sqrt(2),0.),ch.colors[name]


def fermions(tensor, V, alternate):
    """Close two-component products for the two current orientations."""
    q,r,X,Y,_ = frame(ww.masses[V],4,alternate)
    total = np.zeros((3,6),complex)
    for swap,m,f,G,color in fermion_cycles(V):
        p,t,x,y = (r,q,Y,X) if swap else (q,r,X,Y)
        a = ww.masses[V]
        shifts,I = moments(tensor,[np.zeros(4),p,-t],[a,H,a],[f*f,m*m,m*m],alternate)
        # Cartesian rank two over the five letters 1,k0,k1,k2,k3.
        # The two transverse diagonal moments are identical.
        M = np.zeros((3,5,5),complex)
        for i,j in product(range(5),repeat=2):
            if i!=j and max(i,j)>2:
                continue
            n = (i,j)
            M[:,i,j] = I[:,n.count(1),n.count(2),n.count(3)+n.count(4)]
        for i,j in product(range(2),repeat=2):
            if not G[i]*G[j]:
                continue
            basis = ref.sigma,ref.adj
            U = np.array([ref.matrix(u,basis[i]) for u in x])
            T = np.array([ref.matrix(u,basis[j]) for u in y])

            def link(k, spin):
                return np.concatenate(([ref.matrix(shifts[k],basis[spin])],basis[spin]))

            if i==j:
                # Either link next to the Higgs can supply the mass.
                chain = T[:,None] @ link(0,1-j) @ U[:,None]
                poly = m*np.einsum("siab,jba->ijs",chain,link(1,1-i)+link(2,1-j))
                change = 1.
            else:
                # The mass on the opposite link is required. The links next
                # to the Higgs give two momenta or the product of masses.
                chain = T @ U
                poly = f*np.einsum("sab,ibc,jca->ijs",chain,link(1,1-i),link(2,i))
                poly[0,0] += f*m*m*np.trace(chain,axis1=-2,axis2=-1)
                change = .5
            part = np.einsum("nij,ijs->ns",M,poly)
            # Continue (2-D)/(-2) or D/4 in the respective metric traces.
            part[1] -= change*part[0]
            total -= color*m/v*G[i]*G[j]*part
    np.testing.assert_allclose(C*total[:,2:],0.,atol=1.e-12)
    return C*total[:,:2]


@lru_cache(None)
def counterterms(scale):
    u = ew.Unitary(ew.mz, ew.mw, ew.mh, 4*ew.mp.pi/ew.e**2, scale*ew.mz)
    boson = u.counterterms()
    uv,finite = ch.closed(scale,True),ch.closed(scale,False)
    fermion = {k:ew.Terms(uv[k],0,finite[k]) for k in uv}
    relative = 2*(fermion["dv_over_v"]-fermion["ds_over_s"]+fermion["de_over_e"])
    fermion["dM2_W"] = relative*ew.w
    fermion["dM2_Z"] = (relative-2*fermion["dc_over_c"])*ew.z
    return boson, fermion


def project(tensor, V, scale, alternate):
    a = ww.masses[V]
    tree = np.array([H-2*a, -2*a])/v
    result = []
    for proper,t in zip([bosons(tensor,V,alternate),fermions(tensor,V,alternate)],counterterms(scale)):
        relative = t["dM2_"+V]/getattr(ew,V.lower())-t["dv_over_v"]+t["dZ_"+V+V]+t["dZ_HH"]/2
        shift = ch.ct_array(relative)[:,None]*tree
        result.append(np.array([proper,shift]))
    return tree,np.array([*result,sum(result)])


def generate(library, output):
    rows, previous, residuals = [], {}, []
    for scale in (1,2):
        tensor = integrals(library,scale)
        for V in ("Z","W"):
            born,data = project(tensor,V,scale,False)
            repeat = project(tensor,V,scale,True)[1]
            angle = acos(H/(2*ww.masses[V])-1)
            soft = 2*C*ww.e**2*((angle-pi)/tan(angle)-1) if V=="W" else 0.
            for sector,(proper,ct),other in zip(("bosons","fermions","full"),data,repeat):
                uv,finite,ir = proper+ct
                expected = soft*born if sector!="fermions" else 0.
                key = V,sector
                scale_change = 0 if scale==1 else abs(finite-previous[key]-ir*log(4)).max()
                previous[key] = finite
                controls = [abs(uv).max(),abs(ir-expected).max(),scale_change,
                            abs(np.array([proper,ct])-other).max(),abs(proper[0].imag).max()]
                print(V,sector,scale,"B",born,"finite",finite,"errors",*controls)
                residuals.append(controls)
                for i,spin in enumerate(("LL","TT")):
                    rows.append([V,spin,sector,scale*sqrt(ww.z),born[i],proper[0,i].real,
                                 proper[1,i].real,proper[1,i].imag,ct[0,i].real,ct[1,i].real,uv[i].real,
                                 ir[i].real,finite[i].real,finite[i].imag])
    errors = np.max(residuals,axis=0)
    print("Max UV, IR, scale, routing and imaginary UV",*errors)
    if not np.isfinite(errors).all() or max(errors)>1.e-10:
        raise ArithmeticError("Failed virtual controls")
    with output.open("w") as stream:
        table = csv.writer(stream,lineterminator="\n")
        table.writerow("vector spin sector mu born proper_uv proper_re proper_im ct_uv ct_re uv ir re im".split())
        table.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.library,args.output)
