#!/usr/bin/env python3
"""Independent two-component pole variations with an incident charged vector."""
from functools import lru_cache
from math import acosh,tanh,pi
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'charged-boson-madloop'))
from boson_pair import parameters,W,E,S,C,Z,H,V,triple,times,transfer
from elastic import contract as dot,add,minus,mp,frame,STATES
from pair_terms import (act,block,dot as sandwich,external_data,ZERO,I,
                        Terms,weak,spinor,constants,g,shifts)

UP = ('ne','nm','nl','u','c','t')
DOWN = ('e','m','l','d','s','b')
PARTNER = dict(zip(UP+DOWN,DOWN+UP))
GW = E/(mp.sqrt(2)*S)


def channel(process,field):
    f = field.lower()
    if process=='W+W-':
        return 'WW',f,f,1
    if process[1]=='+':
        return 'W'+process[2],f,PARTNER[f],1
    return 'W'+process[2],PARTNER[f],f,-1


@lru_cache(None)
def data(field,sector,scheme):
    # Transfer for the charged scalar, whose chiral projector is
    # opposite to the mass-weighted left-handed W current.
    m,q,A,residue,dm,_ = external_data(field,sector,scheme)
    phi = dm
    if sector=='ew' and field=='t' and scheme in ('physical','linear'):
        mass,l,r = weak.external(field,'U' if scheme=='physical' else 'F')
        phi += Terms(0,0,1j*mp.im(mass.finite/m+(r.finite-l.finite)/2))
    return m,q,A,residue,dm,phi


@lru_cache(None)
def kinematics(process,field,energy,c):
    p,f,b,sign = channel(process,field)
    m,n = (data(q,'ew','physical')[0] for q in (f,b))
    q,pols = frame(p+'hh',energy,c)
    axis = mp.mpf(c)
    E0 = mp.mpf(energy)
    F = (E0**2+m*m-n*n)/(2*E0)
    G = E0-F
    P = mp.sqrt(F**2-m*m)
    r = mp.sqrt(1-axis**2)
    C1,S1 = mp.sqrt((1+axis)/2),mp.sqrt((1-axis)/2)
    if sign<0:
        C1,S1 = -S1,C1
    bigF,bigG = mp.sqrt(F+P),mp.sqrt(G+P)
    X = (F,sign*P*r,0,sign*P*axis)
    Y = (G,-X[1],0,-X[3])
    return (p,f,b,sign,(*q[:2],X,Y),pols[:2],C1,S1,
            (bigF,m/bigF),(bigG,n/bigG))


@lru_cache(None)
def couplings(sector):
    dz,dh,dt,dv,dw,dg,wave,mix,v,kappa,sigma,rho = parameters()
    de,ds2,_,_,_,_,dgg = constants()
    if sector=='qcd':
        dz=dh=dt=dv=dw=dg=de=ds2=dgg=ZERO
        wave,mix,kappa,rho = [{k:ZERO for k in d} for d in (wave,mix,kappa,rho)]
    return dz,dh,dt,dv,dw,dg,wave,mix,v,kappa,sigma,rho,de,ds2,dgg/2


@lru_cache(None)
def variation(process,field,energy,c,spin,sector,scheme='physical'):
    p,f,b,sign,Q,pols,C1,S1,u,v = kinematics(process,field,energy,c)
    h1,h2,h3,h4 = spin
    x = spinor(h3 if sign>0 else h4,False,C1,S1,*u)
    y = spinor(h4 if sign>0 else h3,True,C1,S1,*v)
    a = (pols[0][h1],pols[1][h2])
    return open_line(p,f,b,sign,Q,a,x,y,sector,scheme)


def open_line(p,f,b,sign,Q,a,x,y,sector,scheme='physical'):
    """Use directed momenta in canonical order for both annihilation and transfer.

    The slots carry incoming W, incoming second boson, outgoing fermion
    and outgoing antifermion momenta. In a transfer the crossed legs have
    negative energy and their external states are evaluated before routing.
    """
    k,l,X,Y = Q
    P = add(k,l)
    s = dot(P,P)
    m,q,A,L,dm,pm = data(f,sector,scheme)
    n,t,B,R,dn,pn = data(b,sector,scheme)
    dz,dh,dt,dv,dw,dg,wave,mix,vec,dvec,phi,dphi,de,ds,dgz = couplings(sector)
    wave0 = wave['W']+wave[p[1]]
    born,total = 0,ZERO

    def term(z,shift,i,j):
        nonlocal born,total
        born += z
        total += z*(wave0+(L[i]+R[j])/2+shift)

    def endpoint(index,i,is_row):
        if p[index]=='W':
            return 0,block(a[index],0),GW,dg*GW
        w,r,T,_,d,_ = data(f if is_row else b,sector,scheme)
        if p[index]=='h':
            return 1-i,I,w/V,(d-dv)*w/V
        if p[index]=='A':
            return i,block(a[index],i),E*r,de*E*r+mix['A']*g*T[i]
        return i,block(a[index],i),g*T[i],g*(dgz*T[i]-r*ds)+mix['Z']*E*r

    for index in (0,1):
        if p=='WW':
            if (index==0)!=(f in UP):
                continue
            internal = PARTNER[f]
        else:
            internal = b if index==0 else f
        mi,_,_,_,dmi,_ = data(internal,sector,scheme)
        P = add(X,minus(Q[index]))
        den = dot(P,P)-mi**2
        for i in range(1 if p[index]=='W' else 2):
            for j in range(1 if p[1-index]=='W' else 2):
                r,F,cf,df = endpoint(index,i,True)
                t0,G,cg,dd = endpoint(1-index,j,False)
                spinor_y = act(G,y[j])
                flip = r!=t0
                state = (mi*spinor_y[0],mi*spinor_y[1]) if flip else act(block(P,1-r),spinor_y)
                weight = -sandwich(x[i],act(F,state))/den
                term(cf*cg*weight,dmi*(int(flip)+2*mi**2/den),i,j)
                total += weight*(df*cg+dd*cf)

    if p=='WW':
        J = triple(a[0],a[1],k,l)
        for i in (0,1):
            weight = -sandwich(x[i],act(block(J,i),y[i]))
            term(weight*E**2*q/s,2*de,i,i)
            term(weight*vec['Z']*g*A[i]/(s-Z),dvec['Z']+dgz+dz/(s-Z),i,i)
            total -= weight*vec['Z']*g*q*ds/(s-Z)
            scalar = vec['h']*m/V*dot(*a)*sandwich(x[i],y[1-i])/(s-H)
            term(scalar,dvec['h']+dm-dv+dh/(s-H),i,1-i)
    else:
        u = p[1]
        if u=='h':
            J = times(vec[u],a[0])
            dV,dS = dvec[u],dphi[u]
        else:
            other = 'Z' if u=='A' else 'A'
            J = times(sign*vec[u],triple(a[1],a[0],l,k))
            dV = dvec[u]+mix[u]*vec[other]/vec[u]
            dS = dphi[u]+mix[u]*phi[other]/phi[u]
        vector = -GW*sandwich(x[0],act(block(J,0),y[0]))/(s-W)
        term(vector,dV+dg+dw/(s-W),0,0)
        weight = GW*dot(J,add(k,l))/(W*(s-W))
        gold = dS-dv+(dw-dt)/(s-W)
        if sector=='ew' and scheme!='raw':
            gold += transfer(u)
        term(weight*m*sandwich(x[1],y[0]),gold+pm,1,0)
        term(-weight*n*sandwich(x[0],y[1]),gold+pn,0,1)
    return born,total


@lru_cache(None)
def soft(process,field,energy,c,sector):
    p,f,b,sign,Q,*_ = kinematics(process,field,energy,c)
    m,a = data(f,sector,'physical')[:2]
    n,d = data(b,sector,'physical')[:2]
    if sector=='qcd':
        x = acosh((energy**2-float(m*m+n*n))/(2*float(m*n)))
        return (4/3)*float(weak.model['GG'])**2/(4*pi**2)*((x-1j*pi)/tanh(x)-1)
    charges = (-sign,1 if p=='WW' else 0,a,-d)
    masses = (weak.mw,weak.mw,m,n)
    pole = 0j
    for i in range(4):
        for j in range(i):
            if not charges[i]*charges[j]:continue
            x = acosh(float(dot(Q[i],Q[j])/(masses[i]*masses[j])))
            pole -= float(charges[i]*charges[j])*((x-1j*pi*((i<2)==(j<2)))/tanh(x)-1)
    return float(E**2)/(4*pi**2)*pole
