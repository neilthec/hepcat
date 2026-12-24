"""Two-component Born operators, counterterms and color-space pole controls."""
from cmath import log
from functools import lru_cache
from itertools import product
from math import acosh,tanh,pi
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'charged-current-boson-madloop'))
from variation import (GW,STATES,weak,Terms,ZERO,mp,data,kinematics,block,act,I,
                       V,g,dot,sandwich,spinor,triple,add,minus,E,couplings)
from quark_terms import GS

GS = mp.mpf(str(GS))
A = GS**2/(16*mp.pi**2)
MU = weak.mz
HALF = mp.mpf('.5')
THIRD = mp.mpf(1)/3
# Six active flavors in g_s, zero massless quark flavors at the gluon pole.
GLEG = Terms(-11*HALF*A,0,-A*THIRD*sum(mp.log((MU/q[0])**2)
                                          for f,q in weak.fermions.items() if f in 'udcsbt'))
METRIC = ((16*THIRD,-2*THIRD,4),(-2*THIRD,16*THIRD,4))
ONE = {'G':STATES['A'], **STATES}


@lru_cache(None)
def kinematics_g(name,field,energy,c):
    # Use the same massless vector polarization and the same external
    # two-component spinors as in the photon Born control.
    if name.startswith('W'):
        return kinematics(name.replace('G','A'),field,energy,c)
    from pair_terms import frame
    E0,E1,k,axis,r,_ = frame(name.replace('G','A'),energy,c,1,1)
    def polar(i):
        return {h:frame(name.replace('G','A'),energy,c,*((1,h) if i else (h,1)))[-1][i]
                for h in ONE[name[i]]}
    m = data(field,'ew','physical')[0]
    p = mp.sqrt(E0*E0/4-m*m)
    large = mp.sqrt(E0/2+p)
    Q = ((E1,0,0,k),(E0-E1,0,0,-k),(E0/2,p*r,0,p*axis),(E0/2,-p*r,0,-p*axis))
    return (name,field,field,1,Q,(polar(0),polar(1)),mp.sqrt((1+axis)/2),
            mp.sqrt((1-axis)/2),(large,m/large),(large,m/large))


@lru_cache(None)
def variation(name,field,energy,c,spin,sector,scheme='physical',ward=False):
    _,f,b,sign,Q,pols,C,S,u,v = kinematics_g(name,field,energy,c)
    p = name[0]+name[-1]
    h1,h2,h3,h4 = spin
    x = spinor(h3 if sign>0 else h4,False,C,S,*u)
    y = spinor(h4 if sign>0 else h3,True,C,S,*v)
    eps = tuple(Q[i] if ward and p[i]=='G' and i==p.index('G') else pols[i][spin[i]]
                for i in range(2))
    return open_line(p,f,b,Q,eps,x,y,sector,scheme)


def open_line(p,f,b,Q,eps,x,y,sector,scheme='physical'):
    """Evaluate local terms with directed momenta and external spinors.

    Q holds the two incoming vector or scalar momenta followed by
    outgoing quark and antiquark momenta. Crossed legs carry negative
    energy in these labels. Retain both generator orders in GG.
    """
    _,_,_,dv,_,dg,wave,mix,_,_,_,_,de,ds,dgz = couplings(sector)
    wave0 = (GLEG if sector=='qcd' else ZERO)*p.count('G')
    for key in p:
        if key!='G':
            wave0 += wave[key]
    L = data(f,sector,scheme)[3]
    R = data(b,sector,scheme)[3]

    def endpoint(index,i,at_quark):
        key = p[index]
        if key=='W':
            return 0,block(eps[index],0),GW,dg*GW
        if key=='G':
            return i,block(eps[index],i),GS,ZERO
        m,r,T,_,d,_ = data(f if at_quark else b,sector,scheme)
        if key=='h':
            return 1-i,I,m/V,(d-dv)*m/V
        if key=='A':
            return i,block(eps[index],i),E*r,de*E*r+mix[key]*g*T[i]
        return i,block(eps[index],i),g*T[i],g*(dgz*T[i]-r*ds)+mix[key]*E*r

    born = [0,0]
    delta = [ZERO,ZERO]
    for index in (0,1):
        internal = b if index==0 else f
        mi,_,_,_,dmi,_ = data(internal,sector,scheme)
        P = add(Q[2],minus(Q[index]))
        den = dot(P,P)-mi**2
        for i in range(1 if p[index]=='W' else 2):
            for j in range(1 if p[1-index]=='W' else 2):
                left,F,a,da = endpoint(index,i,True)
                right,D,d,dd = endpoint(1-index,j,False)
                z = act(D,y[j])
                flip = left!=right
                z = (mi*z[0],mi*z[1]) if flip else act(block(P,1-left),z)
                w = -sandwich(x[i],act(F,z))/den
                B = a*d*w
                born[index] += B
                delta[index] += B*(wave0+(L[i]+R[j])/2+dmi*(int(flip)+2*mi**2/den))
                delta[index] += w*(da*d+dd*a)

    if p!='GG':
        return (sum(born),),(delta[0]+delta[1],),0
    # s channel commutator in the two ordered-generator basis.
    J = triple(*eps,*Q[:2])
    total = add(Q[0],Q[1])
    s = dot(total,total)
    commutator = 0
    for i in (0,1):
        B = -GS**2*sandwich(x[i],act(block(J,i),y[i]))/s
        commutator += B
        for k in (0,1):
            born[k] += (1-2*k)*B
            delta[k] += (1-2*k)*B*(wave0+(L[i]+R[i])/2)
    return born,delta,commutator


def inner(coeff,amplitude):
    if len(coeff)==1:
        return 4*coeff[0]*amplitude[0]
    return sum(b*m*a for b,row in zip(coeff,METRIC) for m,a in zip(row,amplitude))


def interference(name,field,energy,c,spin,sector,scheme,missing):
    born,local,comm = variation(name,field,energy,c,spin,sector,scheme)
    ward = variation(name,field,energy,c,spin,sector,scheme,True)[0]
    norm = inner(born,born)
    ct = ZERO
    for i,d in enumerate(local):
        k = (4*born[0] if len(born)==1 else sum(row[i]*z for row,z in zip(METRIC,born)))
        ct += 2*k*d
    rational = 0.
    if name=='GG' and sector=='qcd':
        rational = -4*A*missing*inner(born,[comm,-comm])/energy**2
    return born,float(norm),ct,float(rational),float(inner(ward,ward)/energy**2)


def color_correlations(coeff):
    """Unnormalized T_i.T_j on the Born vector, for 1 or 2 gluons."""
    norm = inner(coeff,coeff)
    if len(coeff)==1:
        return { (2,3):norm/6, (0,2):-3*norm/2, (0,3):-3*norm/2 }
    a,b = coeff
    c34 = inner(coeff,[a/6,b/6,-(a+b)/4])
    c13 = inner(coeff,[-3*a/2,0,b/4])
    c14 = inner(coeff,[0,-3*b/2,a/4])
    c12 = c34-5*THIRD*norm
    return {(0,1):c12,(0,2):c13,(0,3):c14,(1,2):c14,(1,3):c13,(2,3):c34}


def poles(name,field,energy,c,born,sector):
    """Double and single pole of 2 B* V including all colors."""
    count = name.count('G')
    _,f,b,sign,Q,*_ = kinematics_g(name,field,energy,c)
    m,a = data(f,sector,'physical')[:2]
    n,d = data(b,sector,'physical')[:2]
    norm = inner(born,born)
    if sector=='ew':
        masses = [weak.mw,0,m,n]
        charges = [-sign if name.startswith('W') else 0,0,a,-d]
        pole = 0j
        for i in range(4):
            for j in range(i):
                if charges[i]*charges[j]:
                    x = acosh(float(dot(Q[i],Q[j])/(masses[i]*masses[j])))
                    pole -= float(charges[i]*charges[j])*((x-1j*pi*(j>=2))/tanh(x)-1)
        return 0,float(norm*E**2)/(4*pi**2)*pole

    if count==1 and name.startswith('W'):
        Q = (Q[1],Q[0],*Q[2:])
    masses = [0,0,m,n]
    pole = -float((5.5*count+8*THIRD)*norm)
    for (i,j),weight in color_correlations(born).items():
        s = 2*dot(Q[i],Q[j])
        if i>=2:
            x = acosh(float(s/(2*m*n)))
            kernel = -(x-1j*pi)/tanh(x)
        elif j>=2:
            kernel = log(float(MU*masses[j]/s))
        else:
            kernel = log(float(MU*MU/s))+1j*pi
        pole += 2*float(weight)*kernel
    return -6*float(A*norm)*count,2*float(A)*pole
