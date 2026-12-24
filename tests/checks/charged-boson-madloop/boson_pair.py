#!/usr/bin/env python3
"""Charged vector pair checks, real external pole subtractions."""
from functools import lru_cache
from math import acosh,pi,tanh
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'neutral-elastic-madloop'))
from elastic import (frame,add,minus,contract,initial,inputs,mp,Z,H,V,ZERO,
                     varied_inputs,run,arguments)
from pair_terms import weak,constants,Terms,shifts

SLOTS = ('AAWW','AZWW','AhWW','ZZWW','ZhWW','hhWW','WWWW')
W,E,S,C = weak.w,weak.e,weak.sw,weak.cw
dot = contract


def times(x,a):
    return tuple(x*q for q in a)


def triple(A,B,k,q):
    """Two transverse vectors and the remaining open vector index."""
    a = times(dot(A,B),add(k,minus(q)))
    return add(a,add(times(2*dot(A,q),B),times(-2*dot(B,k),A)))


@lru_cache(None)
def parameters():
    de,ds2,dz,dh,dt,dv,dgg = constants()
    ds,dc = ds2/(2*S*S),-ds2/(2*C*C)
    dw = W*(2*dc+dz/Z)
    dg = de-ds
    za = varied_inputs('ew')[-1]
    base,extra = shifts.vector_common()
    az = (extra+ds2)/(S*C)
    a = S/C*za-de
    z = base-dgg/2
    h = shifts.scalar_common()+dv
    # Remove dg/g from the independently computed W-to-pair shift.
    w = shifts.charged_common()-dg
    wave = dict(A=a,Z=z,W=w,h=h)
    mix = dict(A=za,Z=az)
    g = dict(A=E,Z=E*C/S,h=2*W/V)
    dgV = dict(A=de,Z=de+dc-ds,h=dw/W-dv)
    # Relative variations of the charged scalar couplings.
    k = dict(A=-E*mp.sqrt(W),Z=E*S/C*mp.sqrt(W),h=mp.sqrt(W)/V)
    dk = dict(A=de+dw/(2*W),Z=de+ds-dc+dw/(2*W),h=dg)
    return dz,dh,dt,dv,dw,dg,wave,mix,g,dgV,k,dk



@lru_cache(None)
def vector_cuts():
    """Imaginary transverse mass shifts from the open fermion pairs."""
    ct = shifts.ct
    p = shifts.parameters()
    dw = dz = az = 0
    def moments(a,b,s):
        if mp.sqrt(a)+mp.sqrt(b)>=mp.sqrt(s):
            return (0,0,0)
        x = (s+a-b)/(2*s)
        d = mp.sqrt(x*x-a/s)
        return [mp.pi*((x+d)**i-(x-d)**i)/i for i in (1,2,3)]
    for a,t,q,n in ct.species(p):
        b,j,k = moments(a,a,Z)
        v = E/(S*C)*(t/2-q*S*S)
        u = E/(S*C)*t/2
        az += 8*n*weak.C*E*q*v*Z*(j-k)
        dz += 8*n*weak.C*((v*v+u*u)*Z*(j-k)-u*u*a*b)
    for i,(up,down) in enumerate(ct.FAMILIES):
        n = 3 if i<3 else 1
        a = mp.mpf(p[up])**2 if up else 0
        b = mp.mpf(p[down])**2
        b0,j,k = moments(a,b,W)
        dw += n*weak.C*(E/S)**2*(2*W*(j-k)-a*b0-(b-a)*j)
    return dw,dz,az


def transfer(field):
    """Scalar versus longitudinal exchange at a W, V endpoint."""
    # External Z mixing differs by (k_A/k_Z - g_A/g_Z) = -1/(s c).
    w,z,az = vector_cuts()
    return Terms(0,0,1j*dict(A=w/W,Z=(z-w)/(Z-W)+az/(Z*S*C),h=0)[field])


def crossed_frame(name,energy,cosine,slots):
    """Take physical momenta and polarization states to the local subtraction slots."""
    if slots is None:
        return frame(name,energy,cosine)
    if sorted(slots)!=list(range(4)):
        raise ValueError('Expected a permutation of four physical bosons')
    order = ''.join(name[slots.index(i)] for i in range(4))
    p,states = frame(order,energy,cosine)
    return tuple(p[i] for i in slots),tuple(states[i] for i in slots)


def correction(name,energy,cosine,spin,project=True,slots=None):
    p,options = crossed_frame(name,energy,cosine,slots)
    a = [opts[h] for opts,h in zip(options,spin)]
    dz,dh,dt,dv,dw,dg,wave,mix,g,dgV,k,dk = parameters()
    total_wave = sum(wave[q] for q in name)
    born = 0
    variation = ZERO

    def term(b,shift):
        nonlocal born,variation
        born += b
        variation += b*(shift+total_wave)

    def pair(i,j):
        return dot(a[i],a[j])

    def external(i,scalar=False):
        field = name[i]
        couplings,shifts = (k,dk) if scalar else (g,dgV)
        if field=='h':
            return shifts[field]
        other = 'Z' if field=='A' else 'A'
        d = shifts[field]+mix[field]*couplings[other]/couplings[field]
        return d+transfer(field) if scalar and project else d

    def to_z(i):
        return (1,ZERO) if name[i]=='Z' else (0,mix['A'])

    if name=='WWWW':
        # All incoming charge order is + - - +.
        four = 2*pair(0,3)*pair(1,2)-pair(0,1)*pair(2,3)-pair(0,2)*pair(1,3)
        term((E/S)**2*four,2*dg)
        for i,j in ((1,2),(2,1)):
            r = add(p[0],p[i])
            x = dot(r,r)
            J = triple(a[0],a[i],p[0],p[i])
            K = triple(a[3],a[j],p[3],p[j])
            for q,m,delta in (('A',0,ZERO),('Z',Z,dz)):
                term(g[q]**2*dot(J,K)/(x-m),2*dgV[q]+delta/(x-m))
            term(-g['h']**2*pair(0,i)*pair(3,j)/(x-H),2*dgV['h']+dh/(x-H))
        return born,variation

    x = name[:2]
    total = add(p[0],p[1])
    s = energy**2 if slots is None else dot(total,total)
    if x=='hh':
        term(2*W/V**2*pair(2,3),dw/W-2*dv)
        term(6*H*W/V**2*pair(2,3)/(s-H),(dh+dt)/H+dw/W-2*dv+dh/(s-H))
    elif x[1]=='h':
        b,transition = to_z(0)
        J = triple(a[3],a[2],p[3],p[2])
        z = 2*Z/V*g['Z']*dot(a[0],J)/(s-Z)
        term(b*z,dz/Z-dv+dgV['Z']+dz/(s-Z))
        variation += z*transition
    else:
        q,r = x
        four = 2*pair(0,1)*pair(2,3)-pair(0,2)*pair(1,3)-pair(0,3)*pair(1,2)
        term(-g[q]*g[r]*four,external(0)+external(1))
        b,t = to_z(0)
        u,v = to_z(1)
        z = -4*Z*W/V**2*pair(0,1)*pair(2,3)/(s-H)
        term(b*u*z,dz/Z+dw/W-2*dv+dh/(s-H))
        variation += z*(t*u+v*b)

    # Split the metric and charged scalar in the local variations.
    # At tree level they add to the longitudinally completed exchange.
    def endpoint(i,j):
        if name[i]=='h':
            return times(g['h'],a[j])
        charge = 1 if j==3 else -1
        return times(charge*g[name[i]],triple(a[i],a[j],p[i],p[j]))

    for i,j in ((2,3),(3,2)):
        r = add(p[0],p[i])
        D = dot(r,r)-W
        U,T = endpoint(0,i),endpoint(1,j)
        term(dot(U,T)/D,external(0)+external(1)+dw/D)
        term(-dot(U,r)*dot(T,r)/(W*D),external(0,True)+external(1,True)+(dw-dt)/D)
    return born,variation


@lru_cache(None)
def soft(name,energy,cosine,slots=None):
    """Single soft-photon pole of 2B*V divided by the Born square."""
    p,_ = crossed_frame(name,energy,cosine,slots)
    labels = [i for i,q in enumerate(name) if q=='W']
    charges = (-1,1,1,-1)
    pole = 0j
    for k,i in enumerate(labels):
        for j in labels[k+1:]:
            x = float(dot(p[i],p[j])/W)
            y = acosh(abs(x))
            pole -= charges[i]*charges[j]*((y-1j*pi*(x>0))/tanh(y)-1)
    return float(E**2)/(4*pi**2)*pole



def diagnostic():
    from elastic import combine
    from spincheck import comparison
    def raw(*args):
        return correction(*args,project=False)
    keys = 'process energy cosine mu'.split()
    with comparison(keys,'born ir_re ir_im re im'.split()) as check:
        for name in SLOTS:
            linear = combine(name,None,raw,soft)
            projected = combine(name,None,correction,soft)
            for (energy,c),(rows,_,_) in projected.items():
                meta = [name.replace('WW','W+W-'),energy,c,inputs()['MZ']]
                check(meta,linear[energy,c][0],rows)


COUNTS = {
    'AAWW': '5 Born, 853 loops, 167 R2, 0 UV',
    'AZWW': '5 Born, 926 loops, 167 R2, 0 UV',
    'AhWW': '4 Born, 913 loops, 170 R2, 0 UV',
    'ZZWW': '6 Born, 1144(+5) loops, 190 R2, 0 UV',
    'ZhWW': '5 Born, 1195(+2) loops, 206 R2, 0 UV',
    'hhWW': '6 Born, 1148(+3) loops, 202 R2, 0 UV',
    'WWWW': '7 Born, 1431(+6) loops, 302 R2, 0 UV',
}


if __name__=='__main__':
    run(arguments(__doc__),SLOTS,COUNTS,correction,soft)
    diagnostic()
