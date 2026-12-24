"""Direct weak-current variations with two incoming massive quarks."""
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'checks/quark-pair-madloop'))
import quark_terms as qt
from quark_terms import mp,weak,spinor,external,shifts,Terms
from currents import portal,soft


@lru_cache(None)
def tree(legs,energy,cosine,spin):
    q,_,f,_=legs
    E,c=mp.mpf(energy)/2,mp.mpf(cosine)
    C,S=mp.sqrt((1+c)/2),mp.sqrt((1-c)/2)
    def pair(m,h,k,u,v):
        big=mp.sqrt(E+mp.sqrt((E-m)*(E+m)))
        return (spinor(h,False,u,v,big,m/big),
                spinor(k,True,u,v,big,m/big))
    s=4*E*E
    m,Q,A,L,dm,cm,_,G,qm=external(q)
    a,b=pair(m,*spin[:2],1,0)
    neutral=f.startswith('n')
    n=0 if neutral else external(f)[0]
    x,y=pair(n,*spin[2:],C,S)
    if neutral:
        pref,ds,dZ=portal.universal()
        correction=pref+portal.neutrino_field(f)+dZ/(s-weak.z)
        born=0
        ew=qcd=Terms()
        for i in (0,1):
            j=qt.product_current(b,a,x,y,i,0)
            weight=j*(weak.e/(weak.sw*weak.cw))**2/(2*(s-weak.z))
            born+=weight*A[i]
            ew+=weight*(A[i]*(correction+L[i])-Q*ds)
            qcd+=weight*A[i]*G[i]
    else:
        # The off-diagonal lepton pair has no color. The QCD variation
        # receives one quark residue and a quark mass shift only for
        # the scalar and longitudinal currents.
        current=qt.neutral(q,f,s,b,a,x,y)
        born,ew=current.ew,current.dEW
        scalar=-qt.scalar(b,a,1)*qt.scalar(x,y,1)/(s-weak.h)
        sign=4*weak.fermions[q][3]*weak.fermions[f][3]
        scalar+=sign*qt.scalar(b,a,-1)*qt.scalar(x,y,-1)/(s-weak.z)
        qcd=born*G[0]+scalar*m*n/weak.vev**2*qm
    return born,ew,qcd


def variations(legs,energy,cosine,spin,scale=1):
    q,_,f,_=legs
    b,ew,qcd=tree(tuple(legs),energy,cosine,tuple(spin))
    # One closed color trace with a 1/9 initial average.
    B=float(b*b/3)
    local=[]
    for d in (ew,qcd):
        term=2*b*d/3
        pole=term.uv+term.ir
        local.append((float(pole),complex(term.finite+pole*mp.log(scale**2))))
    photon=shifts.soft_pair(q,'EW',energy) if f.startswith('n') else soft(q,f,energy,cosine)
    return B,local,(B*photon,B*shifts.soft_pair(q,'QCD',energy))
