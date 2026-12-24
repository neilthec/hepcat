"""Independent gluon transfer and inverse-annihilation counterterms and poles."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

from order import colors
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'checks/gluon-quark-madloop'))
from operators import A,inner,open_line,color_correlations,data,weak,dot,minus,spinor,ZERO,mp


def boson(x):
    return x in ('A','G','h','Z','W+','W-')


@lru_cache(None)
def coordinates(legs,energy,cosine):
    E,z=mp.mpf(energy),mp.mpf(cosine)
    values={'G':0,'A':0,'Z':weak.mz,'h':weak.mh,'W+':weak.mw,'W-':weak.mw}
    m=tuple(values[q] if boson(q) else data(q.lower(),'ew','physical')[0] for q in legs)
    a,b,c,d=m
    if not (-1<z<1 and E>max(a+b,c+d)):
        raise ValueError('Invalid gluon transfer point')
    r=mp.sqrt(1-z*z)
    e=(E**2+a*a-b*b)/(2*E)
    k=mp.sqrt((e-a)*(e+a))
    f=(E**2+c*c-d*d)/(2*E)
    q=mp.sqrt((f-c)*(f+c))
    Q=((e,0,0,k),(E-e,0,0,-k),(f,q*r,0,q*z),(E-f,-q*r,0,-q*z))
    vectors=[i for i,x in enumerate(legs) if boson(x)]
    quarks=[i for i,x in enumerate(legs) if not boson(x)]
    # The charged endpoint must precede the gluon on the open line.
    # For a neutral vector put G first, matching the color matrices.
    vectors.sort(key=lambda i: 0 if legs[i].startswith('W') else 1 if legs[i]=='G' else 2)
    row,col=sorted(quarks,key=lambda i:(i<2)!=legs[i].isupper())
    return m,Q,(*vectors,row,col)


@lru_cache(None)
def frame(legs,energy,cosine,h):
    m,q,order=coordinates(legs,energy,cosine)
    z=mp.mpf(cosine)
    c,d=mp.sqrt((1+z)/2),mp.sqrt((1-z)/2)
    def state(i):
        anti=legs[i].isupper()
        u,v=(c,d) if i>=2 else (1,0)
        if bool(i%2)!=anti:
            u,v=-v,u
        E=q[i][0]
        big=mp.sqrt(E+mp.sqrt((E-m[i])*(E+m[i])))
        return spinor(h[i],anti,u,v,big,m[i]/big)
    def pol(i):
        x,y=(z,mp.sqrt(1-z*z)) if i>=2 else (1,0)
        if h[i]:
            return (0,-h[i]*x/mp.sqrt(2),(-1,1,1,-1)[i]/mp.sqrt(2),h[i]*y/mp.sqrt(2))
        if legs[i]=='h':
            return (0,0,0,0)
        E=q[i][0]
        sign=(-1)**i
        return (mp.sqrt((E-m[i])*(E+m[i]))/m[i],sign*E*y/m[i],0,sign*E*x/m[i])
    a,b,r,s=order
    label=legs[a][0]+legs[b][0]
    directed=tuple(q[i] if (j<2)==(i<2) else minus(q[i]) for j,i in enumerate(order))
    return label,legs[r].lower(),legs[s].lower(),directed,(pol(a),pol(b)),state(r),state(s)


@lru_cache(None)
def charges(legs,energy,cosine):
    m,Q,order=coordinates(legs,energy,cosine)
    def charge(label):
        if boson(label):
            return {'W+':1,'W-':-1}.get(label,0)
        return data(label.lower(),'ew','physical')[1]*(-1 if label.isupper() else 1)
    charges=[(-1 if i<2 else 1)*charge(f) for i,f in enumerate(legs)]
    if abs(sum(charges))>1.e-12:
        raise ValueError('Charge mismatch')
    ew=0
    for i,j in combinations(range(4),2):
        if not charges[i]*charges[j]:
            continue
        theta=mp.acosh(dot(Q[i],Q[j])/(m[i]*m[j]))
        cusp=(theta-(1j*mp.pi if i//2==j//2 else 0))/mp.tanh(theta)-1
        ew-=charges[i]*charges[j]*cusp
    return ew*weak.e**2/(4*mp.pi**2)


@lru_cache(None)
def kernels(legs,energy,cosine,scale):
    m,q,order=coordinates(legs,energy,cosine)
    a,b,r,s=order
    if legs[a]!='G':
        order=(b,a,r,s)
    mu=weak.mz*scale
    result={}
    for i,j in combinations(range(4),2):
        x,y=order[i],order[j]
        if any(boson(legs[k]) and legs[k]!='G' for k in (x,y)):
            continue
        u=2*dot(q[x],q[y])
        phase=(1j*mp.pi if x//2==y//2 else 0)
        if i>=2:
            t=mp.acosh(u/(2*m[x]*m[y]))
            kernel=-(t-phase)/mp.tanh(t)
        elif j>=2:
            kernel=mp.log(mu*m[y]/u)+phase
        else:
            kernel=mp.log(mu*mu/u)+phase
        result[i,j]=kernel
    return result


@lru_cache(None)
def plane(legs,energy,cosine,h):
    p,f,b,Q,eps,x,y=frame(legs,energy,cosine,h)
    born,ew,comm=open_line(p,f,b,Q,eps,x,y,'ew')
    tree,qcd,_=open_line(p,f,b,Q,eps,x,y,'qcd')
    if born!=tree:
        raise ValueError('Inconsistent gluon Born currents')
    ward=0
    for leg,key in enumerate(p):
        if key!='G':
            continue
        pol=list(eps)
        pol[leg]=Q[leg]
        gauge=open_line(p,f,b,Q,pol,x,y,'ew')[0]
        ward=max(ward,abs(inner(gauge,gauge)/energy**2))
    weight=0
    if p=='GG':
        k=tuple(a+b for a,b in zip(*Q[:2]))
        weight=-4*A*inner(born,[comm,-comm])/dot(k,k)
    return born,ew,qcd,weight,ward


def variations(legs,energy,cosine,h,scale=1,missing=0):
    """Spin-fixed initial-color average. Return missing R2 separately."""
    legs=tuple(legs)
    born,ew,qcd,r2,ward=plane(legs,energy,cosine,tuple(h))
    divisor=colors(legs)
    norm=inner(born,born)
    shifts=[]
    L=mp.log(scale**2)
    count=legs.count('G')
    for i,delta in enumerate((ew,qcd)):
        local=ZERO
        for k,t in enumerate(delta):
            basis=[0]*len(delta)
            basis[k]=1
            local+=2*inner(born,basis)*t
        pole=local.uv+local.ir
        # MSbar coupling renormalization has no accompanying log(mu²).
        change=L*(pole+(7*A*count*norm if i else 0))
        shifts.append((float(pole/divisor),complex((local.finite+change)/divisor)))
    ew=charges(legs,energy,cosine)*norm
    k=kernels(legs,energy,cosine,scale)
    qcd=-(mp.mpf('5.5')*count+mp.mpf(8)/3)*norm
    qcd+=2*sum(k[ij]*weight for ij,weight in color_correlations(born).items())
    double=-6*A*count*norm
    poles=[(0.,complex(ew/divisor)),(float(double/divisor),complex(2*A*qcd/divisor))]
    return float(norm/divisor),shifts,poles,float(missing*r2/divisor),float(ward/divisor)
