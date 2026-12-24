"""Independent, fixed-spin on-shell shifts at direct Compton kinematics."""
from functools import lru_cache
from pathlib import Path
import sys

CHECKS=Path(__file__).resolve().parents[3]/'checks'
sys.path.insert(0,str(CHECKS/'neutrino-boson-madloop'))
from pair_terms import mp,weak,shifts,external_data,spinor,variation,contract


@lru_cache(None)
def frame(process,field,energy,cosine,spin):
    energy=mp.mpf(energy)
    z=mp.mpf(cosine)
    if not (-1<z<1):
        raise ValueError('Expected a noncollinear Compton plane')
    r=mp.sqrt(1-z*z)
    m=external_data(field.lower(),'ew','physical')[0]
    anti=field.isupper()
    c,d=mp.sqrt((1+z)/2),mp.sqrt((1-z)/2)
    def pair(q,h,k,out):
        a={'A':0,'Z':weak.mz,'h':weak.mh}[q]
        if energy<=a+m:
            raise ValueError('Compton point below threshold')
        e=(energy**2+a**2-m**2)/(2*energy)
        p=mp.sqrt((e-a)*(e+a))
        C,S=(z,r) if out else (1,0)
        if q=='h':
            pol=(0,0,0,0)
        elif not h:
            pol=p/a,e*S/a,0,e*C/a
        else:
            # HELAS circular waves. The third slot holds the coefficient of i.
            pol=0,-h*C/mp.sqrt(2),(1 if out else -1)/mp.sqrt(2),h*S/mp.sqrt(2)
        u,v=(c,d) if out else (1,0)
        if not anti:
            u,v=-v,u
        big=mp.sqrt(energy-e+p)
        state=spinor(k,anti,u,v,big,m/big)
        return (e,p*S,0,p*C),(energy-e,-p*S,0,-p*C),pol,state
    p1,p2,a,i=pair(process[0],*spin[:2],False)
    p3,p4,b,f=pair(process[1],*spin[2:],True)
    current=tuple(x-y for x,y in zip(p1,p3))
    row=tuple(-x for x in p2) if anti else p4
    momenta=tuple(tuple(x-y for x,y in zip(row,q)) for q in (p1,tuple(-v for v in p3)))
    return current,(a,b),i if anti else f,f if anti else i,momenta


@lru_cache(None)
def plane(process,field,energy,cosine,spin,sector):
    args=frame(process,field,energy,cosine,spin)
    tree,local=variation(process,field.lower(),sector,'physical',*args)
    m=external_data(field.lower(),sector,'physical')[0]
    theta=mp.acosh(1-contract(args[0],args[0])/(2*m*m))
    soft=4*weak.C*shifts.strength(field.lower(),sector.upper())*(theta/mp.tanh(theta)-1)
    return tree,local,soft


def variations(process,field,energy,cosine,spin,scale=1):
    """Return the Born square, two variations and two poles per initial color."""
    shifts_out=[]
    poles=[]
    tree=None
    for sector in ('ew','qcd'):
        if sector=='qcd' and field.lower() in 'eml':
            shifts_out.append((0.,0j))
            poles.append(0.)
            continue
        b,d,soft=plane(process,field,energy,cosine,spin,sector)
        if tree is not None and b!=tree:
            raise ValueError('Perturbative orders disagree on the tree')
        tree=b
        local=d*(2*b)
        pole=local.uv+local.ir
        shifts_out.append((float(pole),complex(local.finite+mp.log(scale**2)*pole)))
        poles.append(float(b*b*soft))
    return float(tree*tree),shifts_out,poles
