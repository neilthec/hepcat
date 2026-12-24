"""Independent on-shell shifts for a charged weak current in Compton kinematics."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'checks/charged-current-boson-madloop'))
from variation import data,open_line,spinor,weak,mp,dot,minus


@lru_cache(None)
def masses(legs):
    bosons={'A':0,'Z':weak.mz,'h':weak.mh,'W+':weak.mw,'W-':weak.mw}
    return tuple(bosons[q] if q in bosons else data(q.lower(),'ew','physical')[0] for q in legs)


@lru_cache(None)
def momenta(legs,energy,cosine):
    E,z=mp.mpf(energy),mp.mpf(cosine)
    a,b,c,d=masses(legs)
    if not (-1<z<1 and E>max(a+b,c+d)):
        raise ValueError('Invalid Compton point')
    r=mp.sqrt(1-z*z)
    e=(E**2+a*a-b*b)/(2*E)
    k=mp.sqrt((e-a)*(e+a))
    f=(E**2+c*c-d*d)/(2*E)
    q=mp.sqrt((f-c)*(f+c))
    return ((e,0,0,k),(E-e,0,0,-k),(f,q*r,0,q*z),(E-f,-q*r,0,-q*z))


@lru_cache(None)
def frame(legs,energy,cosine,h):
    q=momenta(legs,energy,cosine)
    m=masses(legs)
    a,f,b,g=legs
    if f[0].isupper()!=g[0].isupper():
        raise ValueError('The fermion line must be continuous')
    anti=f[0].isupper()
    z=mp.mpf(cosine)
    c,d=mp.sqrt((1+z)/2),mp.sqrt((1-z)/2)
    def state(i):
        u,v=(c,d) if i==3 else (1,0)
        if not anti:
            u,v=-v,u
        E=q[i][0]
        big=mp.sqrt(E+mp.sqrt((E-m[i])*(E+m[i])))
        return spinor(h[i],anti,u,v,big,m[i]/big)
    def pol(i):
        x,y=(z,mp.sqrt(1-z*z)) if i==2 else (1,0)
        if h[i]:
            return (0,-h[i]*x/mp.sqrt(2),(1 if i else -1)/mp.sqrt(2),h[i]*y/mp.sqrt(2))
        if legs[i]=='h':
            return (0,0,0,0)
        E=q[i][0]
        return (mp.sqrt((E-m[i])*(E+m[i]))/m[i],E*y/m[i],0,E*x/m[i])
    # Restore W+ before W- for the elastic crossing. With a single W
    # put it first and use the charge after taking the bosons incoming.
    exchange=not a.startswith('W') or (a=='W-' and b=='W-')
    bosons=(2,0) if exchange else (0,2)
    sign=1 if (a=='W+' if not exchange else b=='W-') else -1
    if legs[bosons[0]][0]!='W':
        raise ValueError('Need a charged vector for this variation')
    row,col=(1,3) if anti else (3,1)
    directions=(q[0],minus(q[1]),minus(q[2]),q[3])
    route=tuple(directions[i] for i in (*bosons,row,col))
    eps=tuple(pol(i) for i in bosons)
    label='W'+legs[bosons[1]][0]
    return (label,legs[row].lower(),legs[col].lower(),sign,route,eps,state(row),state(col))


@lru_cache(None)
def soft(legs,energy,cosine):
    q=momenta(legs,energy,cosine)
    m=masses(legs)
    def charge(label):
        if label in ('A','Z','h'):
            return 0
        if label in ('W+','W-'):
            return 1 if label=='W+' else -1
        return data(label.lower(),'ew','physical')[1]*(-1 if label[0].isupper() else 1)
    charges=[(-1 if i<2 else 1)*charge(f) for i,f in enumerate(legs)]
    if abs(sum(charges))>1.e-12:
        raise ValueError('Charge mismatch')
    ew=qcd=0
    for i,j in combinations(range(4),2):
        if not charges[i]*charges[j]:
            continue
        theta=mp.acosh(dot(q[i],q[j])/(m[i]*m[j]))
        cusp=(theta-(1j*mp.pi if i//2==j//2 else 0))/mp.tanh(theta)-1
        ew-=charges[i]*charges[j]*cusp
        if (i,j)==(1,3) and legs[1].lower() in 'udcstb':
            qcd+=4*cusp/3
    return tuple(complex(x/(4*mp.pi**2)) for x in (ew*weak.e**2,qcd*weak.model['GG']**2))


@lru_cache(None)
def plane(legs,energy,cosine,h,sector):
    return open_line(*frame(legs,energy,cosine,h),sector)


def variations(legs,energy,cosine,h,scale=1):
    """Born square, EW and QCD on-shell variations and expected complex poles."""
    legs=tuple(legs)
    local=[]
    tree=None
    for sector in ('ew','qcd'):
        if sector=='qcd' and legs[1].lower() not in 'udcstb':
            local.append((0.,0j))
            continue
        b,d=plane(legs,energy,cosine,tuple(h),sector)
        if tree is not None and tree!=b:
            raise ValueError('Perturbative orders disagree on the tree')
        tree=b
        shift=d*(2*b)
        pole=shift.uv+shift.ir
        local.append((float(pole),complex(shift.finite+pole*mp.log(scale**2))))
    return float(tree*tree),local,tuple(float(tree*tree)*x for x in soft(legs,energy,cosine))
