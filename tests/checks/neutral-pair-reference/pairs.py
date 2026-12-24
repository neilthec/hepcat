#!/usr/bin/env python3
"""Independent virtual electroweak corrections for distinct neutrino annihilations."""
import argparse
import csv
from functools import lru_cache
from itertools import product
from math import acosh, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent/"charged-decay-reference"))
import charged as ch
import lower

ww, ew, b, v, ref, mp = ch.ww, ch.ew, ch.b, ch.v, ch.ref, ch.mp
lower.mass = v.mass
neutrinos = ("ne", "nm", "nl")
channels = [(a, b) for a in neutrinos for b in "udcsbteml" if ch.partners[a]!=b]
channels += [("ne","nm"), ("ne","nl"), ("nm","nl")]
grid = [(500.,.4),(800.,-.27)]


def boxes(tensor, beam, field, energy, cosine):
    """Use the rank-two Cartesian division with the physical doublet partner masses."""
    m, charge, t = ch.species64(field)
    E = energy/2
    u, qi0, ti = ch.species64(beam)
    initial, anti = ref.external(E, u, 1.)
    out, antiout = ref.external(E, m, cosine)
    P = np.array([energy, 0., 0., 0.])
    p1 = np.array([E, 0., 0., sqrt(E*E-u*u)])
    p = sqrt(E*E-m*m)
    p3 = np.array([E, p*sqrt(1-cosine**2), 0., p*cosine])
    s, d, h = energy**2, m*m, u*u
    result = np.zeros((3, 2, 2, 2, 2), complex)
    for X in ("Z", "W"):
        # Neutral exchange gives both orders. Charge fixes the W order.
        mi, mf = (ch.species64(ch.partners[a])[0] if X=="W" else ch.species64(a)[0]
                  for a in (beam,field))
        M = v.mass[X]
        for direct in ([t*ti > 0] if X=="W" else [False, True]):
            target = p3 if direct else P-p3
            sign = 1 if direct else -1
            delta = p1-target
            moments = [
                tensor([-P, -target], [s, d, d], [M, M, mf]),
                tensor([-P, -p1], [s, h, h], [M, M, mi]),
                tensor([-P], [s], [M, M]),
                tensor([-p1, -P, -target], [h, h, d, d, s, -delta @ delta], [M,mi,M,mf]),
            ]
            for (i, x), (j, y) in product(lower.polarizations(X), repeat=2):
                near, far = ((X, i), (X, j)) if direct else ((X, j), (X, i))
                start = lower.endpoint((X,i), initial, p1, -1, u, mi, u, qi0, ti)
                end = lower.endpoint((X,j), anti, P-p1, 1, u, u, mi, qi0, ti)
                left = lower.endpoint(near, out, p3, -1, m, m, mf, charge, t)
                right = lower.endpoint(far, antiout, P-p3, 1, m, mf, m, charge, t)
                hi, qi = lower.shifted(lower.divide(end, start, mi), p1, -1)
                hf, qf = lower.shifted(lower.divide(left, right, mf), sign*target, -sign)
                for integral, (uu,vv) in zip(moments, ((qi,hf),(hi,qf),(qi,qf),(hi,hf))):
                    result[:2] += x*y*np.einsum("aji,vab,bkl->vijkl", uu, integral, vv)
    return ww.C*result


@lru_cache(None)
def factors(energy,scale):
    """Two-point insertions and parameter changes on the Z and photon channels."""
    u, t = ch.common(scale)
    s = mp.mpf(energy)**2
    z = ew.z

    def closed(p):
        zz = az = ew.Terms()
        for name,(mass,charge,t3) in ch.species.items():
            a, n = mass**2, ch.colors[name]
            gv = (t3/2-charge*ew.sw**2)/(ew.sw*ew.cw)
            ga = t3/(2*ew.sw*ew.cw)
            B = (u.bubble(p,a,a).value if a else
                 ew.Terms(1,0,2+mp.log(u.mu2/p)+1j*mp.pi))
            A = u.log(a) if a else ew.Terms()
            vector = n*ew.e**2*ew.C*4/3*((p+2*a)*B-2*a*A-p/3)
            zz += (gv**2+ga**2)*vector-2*ew.C*n*z*a*B/ew.vev**2
            az += gv*charge*vector
        return zz,az

    zz,az = closed(s)
    dm = closed(z)[0]
    dm = ew.Terms(dm.uv, dm.ir, mp.re(dm.finite))
    weak = (2*(t["de_over_e"]-t["ds_over_s"]-t["dc_over_c"])
            -(u.sigma("ZZ", s)+zz-t["dM2_Z"]-dm)/(s-z))
    mixing = -2*ew.sw*t["ds_over_s"]/ew.cw-(u.sigma("AZ",s)+az)/s
    return tuple(np.array([complex(x.uv),complex(x.finite),complex(x.ir)]) for x in (weak,mixing))


@lru_cache(None)
def shifts(field,scale):
    """Real field residues for each external spinor pair."""
    u, _ = ch.common(scale)
    m, charge, _ = ch.species[field]
    if m:
        _, L, R = ch.external(field,scale)
        _, photo = ch.massless_shifts(m,(ew.e*charge)**2,scale)
        return ch.ct_array(L+photo),ch.ct_array(R+photo)

    # For the neutrino project the momentum coefficient at p²=0 before
    # division. No neutrino Yukawa or right-handed coupling is present.
    L = ew.Terms()
    partner2 = ch.species[ch.partners[field]][0]**2
    for a,t,g in ((partner2,ew.w,ew.e**2/(2*ew.sw**2)),
                  (0,ew.z,ew.e**2/(4*ew.sw**2*ew.cw**2))):
        B = u.bubble(0,a,t).value
        Q = ew.Terms(mp.mpf(".5"),0,mp.quad(lambda x:x*mp.log(u.mu2/(a*(1-x)+t*x)),[0,1]))
        L += ew.C*g*(2*Q-ew.dim(Q)+B+(u.A(a)+a*(B-Q))/t)
    return ch.ct_array(L), np.zeros(3)


def photon_neutrino(tensor,energy,external,partner,states,basis):
    """The induced neutrino photon current requires both charged attachments."""
    p,q = (basis @ s for _,s in states)
    f = partner[0]
    I = tensor([-p,-q], [0.,energy**2,0.], [ww.w,f*f,f*f])
    source = basis.T.reshape(4,2,2)
    terms = [(ref.vertex("A",i,f,*partner),source[i],0) for i in range(1,4)]

    def links(state):
        k = np.vstack([np.zeros(4),energy*basis])
        line = np.array([[v.raw_ends(point,"W",i,external,partner,state)
                          for point in k] for i in range(4)])
        line[:,1:] = (line[:,1:]-line[:,:1])/energy
        return np.einsum("ij,jabcd->iabcd",basis,line)
    raw = v.contracted(links(states[0]),links(states[1]),terms)[0].reshape(4,5,4,5,2,2,4)
    result = np.zeros((2,3,4,2,2),complex)
    for axis in (2,3):
        slots = [0,1,2,axis+1]
        block = raw[:,slots][:,:,:,slots]
        for full in (False,True):
            spin = ww.projector(ww.polynomial(axis),"W",full)
            poly = np.einsum("iajbuvh,cdij->abcdhuv",block,spin)
            result[int(full),:2] += ww.average(I,poly,4,axis,full)
    result[1,1] -= result[0,0]
    loop = b.open_line("W","W",external,f,states,basis)
    source = np.zeros((3,4,4))
    source[0,1:,1:] = np.eye(3)
    I = tensor([-p,-q], [0.,energy**2,0.], [f*f,ww.w,ww.w])
    vector = b.evaluate("W","W",loop,source.reshape(3,4,2,2),p,q,.5,I,True,np.zeros(4))
    result[1,:2] += vector.reshape(2,2,2,4).transpose(0,3,1,2)
    return ww.C*result[1]


def current(tensor,field,leg,energy,cosine,scale,*,inverse=False):
    """Spatial spin projections. Each pair has a common three-axis basis."""
    ext,partner = (ch.species64(name) for name in (field,ch.partners[field]))
    angle = cosine if leg else 1.
    states = v.line(leg,ext,energy,angle)
    basis = b.axes(angle,False)
    tree,L,R = ch.currents("Z",ext,states,basis)
    photon = ext[1]*ww.e*(L+R)
    dz = ch.two_bosons(tensor,"Z",energy,ext,partner,states,basis,False)
    for name in (("W","Z","h","A") if ext[0] else ("W","Z")):
        internal = partner if name=="W" else ext
        dz += ch.two_fermions(tensor,"Z",energy,name,ext,internal,states,basis)
    left,right = shifts(field,scale)
    _,Q,T = ext
    gL, gR = ww.g/ww.cw*(T-Q*ww.sw**2), -ww.g/ww.cw*Q*ww.sw**2
    dz += gL*left[:,None,None,None]*L+gR*right[:,None,None,None]*R
    da = np.zeros_like(dz) if bool(leg)!=inverse else photon_neutrino(tensor,energy,ext,partner,states,basis)

    def rotate(x):
        value = np.einsum("ij,...jab->...iab",basis.T,x)[...,1:,:,:]
        return value if leg else value.swapaxes(-1,-2)
    return tuple(map(rotate,(tree,photon,dz,da)))


def feynman_sum(incident,final,box,energy,scale,*,inverse=False):
    """Contract the two currents, plus the box and corrected neutral exchange."""
    # The neutrino current is conserved. Put the neutral side first
    # in the algebra, and restore the physical spin order below.
    if inverse:
        incident,final=final,incident
    J,_,dJ,dA = incident
    K,A,dK,_ = final
    s = energy**2

    def exchange(left,right):
        if inverse:
            left,right=right,left
        return -np.einsum("...aij,...akl->...ijkl",left,right)
    born = exchange(J,K)/(s-ww.z)
    mix = exchange(J,A)/(s-ww.z)
    weak,mixing = factors(energy,scale)
    terms = [exchange(dJ,K)/(s-ww.z), exchange(J,dK)/(s-ww.z), exchange(dA,A)/s, box,
             weak[:,None,None,None,None]*born, mixing[:,None,None,None,None]*mix]
    return born, sum(terms)

def generate(folder, output):
    rows, checks, previous = [], [], {}
    if len(set(channels))!=27:
        raise ValueError("Invalid flavor census")
    for scale in (1,2):
        # Both wrappers share the integral library. Finish the rank-two
        # box reduction before initializing the rank-six vertex calls.
        tensor = lower.tensors(folder/"ew-weak-lower-reference.so",ww.z*scale*scale)
        four = {(a,b,E,x):boxes(tensor,a,b,E,x) for a,b in channels for E,x in grid}
        library = folder/"ew-ww-current-reference.so"
        tensor = ww.tensors(library)
        if scale != 1:
            lib = ww.ct.CDLL(str(library.resolve()))
            lib.start.argtypes = [ww.ct.c_double]
            lib.start.restype = ww.ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ValueError("Need binary128 COLLIER")
        pair = lru_cache(None)(current)
        for (a,b,E,x), box in four.items():
            incoming = pair(tensor,a,0,E,x,scale)
            outgoing = pair(tensor,b,1,E,x,scale)
            tree,total = feynman_sum(incoming,outgoing,box,E,scale)
            uv,finite,ir = total
            norm = np.linalg.norm(tree)
            if not norm or not np.isfinite(total).all():
                raise ArithmeticError("Invalid reference")
            m, charge, _ = ch.species64(b)
            soft = 0
            if m:
                r = E**2/(2*m*m)-1
                soft = 2*ww.C*(ww.e*charge)**2*((acosh(r)-1j*pi)/sqrt(1-1/r**2)-1)
            check = [abs(tree.imag).max(),abs(uv).max(),abs(ir-soft*tree).max()]
            off = np.ones(tree.shape,bool)
            if m:
                off[0,1] = False
            else:
                off[0,1,0,1] = False
            check.append(max(abs(y[off]).max() for y in (tree,finite,ir)))
            key = a,b,E,x
            if scale==1:
                previous[key] = finite
                check.append(0.)
            else:
                check.append(abs(finite-previous[key]-log(4)*ir).max())
            checks.append(np.array(check)/norm)
            for idx in np.ndindex(tree.shape):
                if off[idx]:
                    continue
                rows.append([a,b,E,x,scale*sqrt(ww.z),*(2*i-1 for i in idx),tree[idx].real,
                             ir[idx].real,ir[idx].imag,finite[idx].real,finite[idx].imag])
    errors = np.max(checks,axis=0)
    print(len(rows),"signed EW spins. Max tree phase, UV, soft, forbidden spins, scale / Born norm",*errors)
    if len(rows)!=396 or not np.isfinite(errors).all() or np.max(errors)>2.e-11:
        raise ArithmeticError("Failed signed electroweak controls")
    with output.open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow("beam field energy cosine mu h1 h2 h3 h4 born ir_re ir_im re im".split())
        writer.writerows(rows)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library_folder", type=Path)
    parser.add_argument("output", type=Path)
    options = parser.parse_args()
    generate(options.library_folder, options.output)
