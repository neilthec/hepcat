#!/usr/bin/env python3
"""Independent signed Feynman test of the analytically continued Z W− W+ vertex."""
import argparse
import csv
from itertools import product
from math import acos, log, pi, sqrt, tan
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "closed-hvv-reference"))
import hvv

out, ref, ch, ew = hvv.out, hvv.ref, hvv.ch, hvv.ew
W, Z, E = ref.w, ref.z, sqrt(ref.z)/2
k = 1j*sqrt(W-E**2)
labels = ["".join(s) for s in product("zxy", "Lxy", "Lxy")]


def frame(D=4):
    """The right-handed spatial basis in the moment library is z,x,y."""
    t,z,x,y = np.eye(D)[:4]
    q,r = E*t+k*z, E*t-k*z
    L,R = (k*t+E*z)/ref.mw, (k*t-E*z)/ref.mw
    basis = dict(z=z,x=x,y=y)
    U = np.stack([basis[s[0]] for s in labels])
    X = np.stack([L if s[1]=='L' else basis[s[1]] for s in labels])
    Y = np.stack([R if s[2]=='L' else basis[s[2]] for s in labels])
    metric = np.array([1.]+[-1.]*(D-1))
    for a,p in zip((U,X,Y),(-q-r,q,r)):
        np.testing.assert_allclose((a*metric)@p, 0., atol=1.e-13)
        np.testing.assert_allclose(np.sum(a*a*metric,axis=1), -1., atol=1.e-13)
    return q,r,[U,X,Y],metric


def tree():
    q,r,(U,X,Y),metric = frame()
    J = ((q-r)*np.sum(X*Y*metric,axis=1)[:,None] +
         2*Y*((X*metric)@r)[:,None] - 2*X*((Y*metric)@q)[:,None])
    return ref.g*ref.cw*np.sum(U*J*metric,axis=1)


def contraction(i, links, edges, axis, D):
    """Contract the cubic and quartic terms as polynomials before integration."""
    q,r,external,metric = frame(D)
    names = ["Z","-","+"]
    momenta = []
    for shift in edges:
        p = np.eye(D,dtype=complex)[[0,0,1,axis]]
        p[0,:4] = shift
        momenta.append(p)
    P = [out.projector(x,p,metric,True) for x,p in zip(links,momenta)]

    def cubic(index,left,right):
        kind = [names[index],out.opposite[links[left]],links[right]]
        L,R = momenta[left],momenta[right]
        np.testing.assert_allclose((L-R)[0],[-q-r,q,r][index],atol=1.e-13)
        return out.cubic(kind,(L-R,-L,R),external[index],metric)

    if i is None:
        chain = [P[0], cubic(2,0,2), P[2], cubic(0,2,1), P[1], cubic(1,1,0)]
        sign = -1
    else:
        j,l = (n for n in range(3) if n!=i)
        kind = [names[j],names[l],out.opposite[links[0]],links[1]]
        quartic = out.quartic(kind,external[j],external[l],metric)
        chain = [P[0],quartic,P[1],cubic(i,1,0)]
        sign = 1
    M = chain[0]
    for N in chain[1:]:
        M = out.multiply(M,N)
    result = {}
    bound = max(abs(a).max()*sqrt(Z)**sum(t) for t,a in M.items())
    for ix,a in M.items():
        if ix[2]%2:
            continue
        value = sign*np.trace(a,axis1=-2,axis2=-1)
        if sum(ix)>6:
            if abs(value).max()*sqrt(Z)**sum(ix)>1.e-11*bound:
                raise ArithmeticError("Unexpected rank above six")
        else:
            result[ix] = value
    return result


def bosons(tensor,alternate):
    q,r = frame()[:2]
    total = np.zeros((3,len(labels)),complex)
    for _,i,links,sym in out.cycles("Z"):
        if i is None:
            shifts, inv = [q,-r], [W,Z,W]
        else:
            shifts, inv = [[-q-r,q,r][i]], [[Z,W,W][i]]
        masses = [out.mass2[j] for j in links]
        edges,I = hvv.moments(tensor,[np.zeros(4),*shifts],inv,masses,alternate,"A" in links)
        for axis in (2,3):
            four,five = [contraction(i,links,edges,axis,D) for D in (4,5)]
            # With at most two equal transverse polarizations, the angular
            # average is fixed by the parallel and perpendicular directions.
            parallel = np.array([3 if s.count("y")==2 else 2 for s in labels])
            for ix,A in four.items():
                n = ix[2]//2
                weight = (1.,2.,8/3,16/5)[n]/2
                derivative = np.where(axis==parallel,1,-1)-(0.,1.,1.5,11/6)[n]
                J = sym*weight*I[(slice(None),*ix)]
                total += J[:,None]*A
                total[1] += J[0]*(derivative*A-2*(five[ix]-A))
    return ref.C*total


def rank_three(moments,origin):
    """Cartesian tensor of the original loop momentum after a routing shift."""
    t = np.zeros((2,5,5,5),complex)
    for ix in product(range(5),repeat=3):
        if ix.count(3)%2 or ix.count(4)%2:
            continue
        t[(slice(None),*ix)] = moments[:,ix.count(1),ix.count(2),ix.count(3)+ix.count(4)]
    shift = np.eye(5,dtype=complex)
    shift[1:,0] = origin
    return np.einsum("nijk,ai,bj,ck->nabc",t,shift,shift,shift,optimize=True)


def fermions(tensor,alternate,common_mass=None):
    """Two-component chiral traces with complete, color-weighted generations."""
    q,r,(U,X,Y),metric = frame()
    terms = []
    for up,down,_,_ in ch.doublets:
        for field in (down,up):
            m,Q,t = ch.species64(field)
            partner = ch.species64(ch.partners[field])[0]
            if common_mass is not None:
                m = partner = common_mass
            couplings = (ref.e*Q, ref.g/ref.cw*(t-Q*ref.sw**2),
                         -ref.g/ref.cw*Q*ref.sw**2, m/ref.vev)
            first = q if t<0 else r
            edges,I = hvv.moments(tensor,[np.zeros(4),-first,-q-r],[W,W,Z],
                                  [m*m,partner**2,m*m],alternate)
            A = rank_three(I[:2],edges[0])
            # A metric pair on the left-handed trace brings (2-D)/(-2).
            A[1] -= A[0]
            terms.append((t,m,couplings,ch.colors[field]*ref.C*ref.g**2/2*A))
    result = np.zeros((3,len(labels)),complex)
    for j,(u,x,y) in enumerate(zip(U,X,Y)):
        # vertex also checks the electromagnetic and broken neutral identities.
        result[:2,j] = ref.vertex(terms,q,r,x,y)[1]@u
    return result


def project(tensor,scale,alternate):
    B = tree()
    result = []
    for proper,t in zip([bosons(tensor,alternate),fermions(tensor,alternate)],hvv.counterterms(scale)):
        relative = (t["de_over_e"]-t["ds_over_s"]+t["dc_over_c"]
                    +t["dZ_WW"]+t["dZ_ZZ"]/2+ew.sw/ew.cw*t["dZ_AZ"]/2)
        shift = ch.ct_array(relative)[:,None]*B
        result.append(np.array([proper,shift]))
    return B,np.array([*result,sum(result)])



def check_spins(values,odd_allowed):
    """A quarter turn around the pair axis and CP relate the active rows."""
    active = {"zLL","zxx","zyy","xLx","xxL","yLy","yyL"}
    if odd_allowed:
        active.update(("xyL","yxL","xLy","yLx"))
    np.testing.assert_allclose(values[..., [s not in active for s in labels]],0.,atol=1.e-12)
    for s,r,sign in [("zxx","zyy",1), ("xLx","yLy",1), ("xxL","yyL",1),
                     ("xLx","xxL",-1), ("xyL","yxL",-1),
                     ("xLy","yLx",-1), ("xLy","xyL",-1)]:
        np.testing.assert_allclose(values[...,labels.index(s)],
                                   sign*values[...,labels.index(r)],atol=1.e-12,rtol=0.)


def check_anomaly(tensor):
    # Local parity-odd ambiguity proportional to the sum of doublet charges.
    for i in range(3):
        family = ch.doublets[i][:2]+ch.doublets[i+3][:2]
        for n in (1,2): # electric charge, then T3
            total = sum(ch.colors[f]*ch.species[f][n] for f in family)
            if abs(total)>1.e-40:
                raise ArithmeticError("Incomplete generation")
    # A common-mass control removes all parity-odd form factors.
    degenerate = fermions(tensor,False,common_mass=35.)
    check_spins(degenerate,False)
    if abs(degenerate[1]).max()<1.e-6:
        raise ArithmeticError("Empty control")


def generate(library,output):
    rows, previous, residuals = [], {}, []
    for scale in (1,2):
        tensor = hvv.integrals(library,scale)
        if scale==1:
            check_anomaly(tensor)
        born,data = project(tensor,scale,False)
        check_spins(born,False)
        repeat = project(tensor,scale,True)[1]
        angle = acos(Z/(2*W)-1)
        soft = 2*ref.C*ref.e**2*((angle-pi)/tan(angle)-1)
        for sector,(proper,ct),other in zip(("bosons","fermions","full"),data,repeat):
            uv,finite,ir = proper+ct
            check_spins(proper,sector!="bosons")
            check_spins(ct,False)
            expected = soft*born if sector!="fermions" else 0.
            scale_change = 0 if scale==1 else abs(finite-previous[sector]-ir*log(4)).max()
            previous[sector] = finite
            controls = [abs(uv).max(),abs(ir-expected).max(),scale_change,
                        abs(np.array([proper,ct])-other).max()]
            print(sector,scale,"errors",*controls,flush=True)
            residuals.append(controls)
            for j,spin in enumerate(labels):
                pairs = (born[j],proper[0,j],proper[1,j],ct[0,j],ct[1,j],uv[j],ir[j],finite[j])
                rows.append([spin,sector,scale*sqrt(Z),*(z for x in pairs for z in (x.real,x.imag))])
    errors = np.max(residuals,axis=0)
    print("Max UV, IR, scale, routing",*errors)
    if not np.isfinite(errors).all() or max(errors)>1.e-10:
        raise ArithmeticError("Failed virtual controls")
    with output.open("w") as stream:
        table = csv.writer(stream,lineterminator="\n")
        fields = "born proper_uv proper ct_uv ct uv ir full".split()
        table.writerow(["spin","sector","mu",*(f+"_"+p for f,p in product(fields,("re","im")))])
        table.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.library,args.output)
