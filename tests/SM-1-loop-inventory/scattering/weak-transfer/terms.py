"""Independent on-shell shifts in the massive charged-transfer Born weights."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'checks/quark-pair-madloop'))
import quark_terms as qt
from quark_terms import mp,spinor,Terms,weak
from currents import portal

from beams import group


@lru_cache(None)
def external(f):
    if f.startswith('n'):
        return (0,0,(),(portal.neutrino_field(f),Terms()),Terms(),Terms(),Terms(),
                (Terms(),Terms()),Terms())
    info=qt.external(f)
    if f not in ('e','m','l'):
        return info
    return (*info[:7],(Terms(),Terms()),Terms())


@lru_cache(None)
def kinematics(legs,energy,cosine):
    E,z=mp.mpf(energy),mp.mpf(cosine)
    masses=tuple(external(q.lower())[0] for q in legs)
    a,b,c,d=masses
    Ei=(E**2+a*a-b*b)/(2*E)
    Ef=(E**2+c*c-d*d)/(2*E)
    p=mp.sqrt((Ei-a)*(Ei+a))
    r=mp.sqrt((Ef-c)*(Ef+c))
    t=a*a+c*c-2*(Ei*Ef-p*r*z)
    momenta=((Ei,0,p),(E-Ei,0,-p),(Ef,r*mp.sqrt(1-z*z),r*z),(E-Ef,-r*mp.sqrt(1-z*z),-r*z))
    return masses,momenta,t


def direction(legs):
    return ((2,0) if legs[0][0].isupper() else (0,2))+((1,3) if legs[1][0].isupper() else (3,1))


@lru_cache(None)
def tree(legs,energy,cosine,h):
    """Vector plus individual massive scalar terms with independent shifts."""
    m,p,t=kinematics(legs,energy,cosine)
    def state(i):
        anti=legs[i][0].isupper()
        z=1 if i<2 else mp.mpf(cosine)
        c,s=mp.sqrt((1+z)/2),mp.sqrt((1-z)/2)
        if bool(i%2)!=anti:
            c,s=-s,c
        large=mp.sqrt(p[i][0]+mp.sqrt((p[i][0]-m[i])*(p[i][0]+m[i])))
        return spinor(h[i],anti,c,s,large,m[i]/large)
    indices=direction(legs)
    x,y,u,v=map(state,indices)
    labels=tuple(legs[i].lower() for i in indices)
    return qt.charged(labels,t,y,x,u,v,external)


@lru_cache(None)
def soft(legs,energy,cosine):
    m,p,_=kinematics(legs,energy,cosine)
    charges=[external(f.lower())[1]*(1 if (i<2)==f[0].isupper() else -1)
             for i,f in enumerate(legs)]
    if abs(sum(charges))>1.e-12:
        raise ValueError('Nonconserving charge')
    qed=qcd=0
    for i,j in combinations(range(4),2):
        if not (m[i] and m[j]):
            continue
        y=(p[i][0]*p[j][0]-p[i][1]*p[j][1]-p[i][2]*p[j][2])/(m[i]*m[j])
        theta=mp.acosh(y)
        cusp=(theta-(1j*mp.pi if i//2==j//2 else 0))/mp.tanh(theta)-1
        qed-=charges[i]*charges[j]*cusp
        if j-i==2 and legs[i].lower() in 'udcstb':
            qcd+=4*cusp/3
    return tuple(complex(x/(4*mp.pi**2)) for x in (qed*weak.e**2,qcd*qt.g2))


def variations(legs,energy,cosine,h,scale):
    """Return the color-summed Born, two counterterms and the two complex poles."""
    t=tree(legs,energy,cosine,h)
    born=float(3**group(legs)*t.ew**2)
    shifts=[]
    for local in (t.dEW,t.dQonE):
        shift=local*(2*3**group(legs)*t.ew)
        pole=shift.uv+shift.ir
        shifts.append((float(pole),complex(shift.finite+pole*mp.log(scale**2))))
    return born,shifts,tuple(born*x for x in soft(legs,energy,cosine))
