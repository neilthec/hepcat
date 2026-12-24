"""Independent differentiations and soft projections of four-quark trees."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
for base in ('charged-pair-full-madloop','elastic-pair-madloop',
             'semileptonic-current-madloop'):
    sys.path.insert(0,str(HERE.parent/base))
from currents import weak, mp, shifts, constants, cut, GS
from semileptonic import charged_parameters
from elastic_check import spinor, dot, scalar

Terms = weak.Terms
g2 = mp.mpf(str(GS))**2
BETA = 7*g2/(16*mp.pi**2)
THIRD = mp.mpf(1)/3


def state(beam,field,sector):
    if sector=='charged':
        partners = dict(zip('udcstb','duscbt'))
        if beam==field or (beam in 'uct')!=(field in 'uct'):
            raise ValueError('Expected two distinct charged currents of the same sign')
        return beam,partners[beam],field,partners[field]
    return beam,beam,field,field


@lru_cache(None)
def external(q):
    # Real on-shell subtraction and transfer between real external pole
    # prescriptions. Only the top can have a charged-current cut.
    m,n,Q,T = weak.fermions[q]
    dm,left,right = shifts.field_shifts(q,'EW')
    dq,ql,qr = shifts.field_shifts(q,'QCD')
    z = (T-Q*weak.sw**2,-Q*weak.sw**2)
    chi,phi = dm,dm
    if m>n+weak.mw:
        left += Terms(0,0,1j*cut(m,n)[2])
        mass,L,R = weak.external(q,'U')
        jump = (R.finite-L.finite)/2
        chi += Terms(0,0,1j*mp.im(mass.finite/m+sum(z)/(z[0]-z[1])*jump))
        phi += Terms(0,0,1j*mp.im(mass.finite/m+jump))
    return m,Q,z,(left,right),dm,chi,phi,(ql,qr),dq


class Tree:
    """A single ordering before the color projection."""
    def __init__(self):
        self.ew = self.gg = self.rational = 0
        self.dEW = self.dQonE = self.dEonQ = self.dGG = Terms()

    def weak(self,born,ew,qcd):
        self.ew += born
        self.dEW += ew*born
        self.dQonE += qcd*born

    def gluon(self,born,ew,qcd,k):
        self.gg += born
        self.dEonQ += ew*born
        self.dGG += qcd*born
        # Coefficient of the sum of mass squares in the four UFO slots
        # that supply only the mass-independent gg vacuum R2 vertex.
        self.rational -= 2*g2/(16*mp.pi**2*k)*born

    def add(self,other,factor_s,factor_o):
        for key in ('ew','dEW','dQonE'):
            setattr(self,key,getattr(self,key)+factor_s*getattr(other,key))
        for key in ('gg','rational','dGG','dEonQ'):
            setattr(self,key,getattr(self,key)+factor_o*getattr(other,key))


def product_current(a,b,x,y,i,j):
    crossed = dot(a[i],y[j])*dot(x[j],b[i])
    return 2*(dot(a[i],b[i])*dot(x[j],y[j])-crossed if i==j else crossed)


def neutral(q,r,k,a,b,x,y):
    """Two neutral endpoints, invariant k, with their signed column pairs."""
    e,sw,cw = weak.e,weak.sw,weak.cw
    dE,ds,dZ,dH,dT,dv,pref = constants()
    mi,qi,A,fi,dm,cm,_,gi,qm = external(q)
    mf,qf,B,ff,dn,cn,_,gf,qn = external(r)
    tree = Tree()
    for i,j in product((0,1),repeat=2):
        J = product_current(a,b,x,y,i,j)
        W = fi[i]+ff[j]
        G = gi[i]+gf[j]
        tree.weak(J*e**2*qi*qf/k, W+2*dE, G)
        tree.weak(J*A[i]*B[j]*(e/(sw*cw))**2/(k-weak.z),
                  W+pref+dZ/(k-weak.z)-(qi/A[i]+qf/B[j])*ds,G)
        tree.gluon(J*g2/k,W,G,k)
    W = (sum(fi)+sum(ff))/2-2*dv
    G = (sum(gi)+sum(gf))/2+qm+qn
    Y = mi*mf/weak.vev**2
    tree.weak(-Y*scalar(a,b,1)*scalar(x,y,1)/(k-weak.h),
              W+dm+dn+dH/(k-weak.h),G)
    isospin = 4*weak.fermions[q][3]*weak.fermions[r][3]
    tree.weak(isospin*Y*scalar(a,b,-1)*scalar(x,y,-1)/(k-weak.z),
              W+cm+cn+(dZ-dT)/(k-weak.z),G)
    return tree


def charged(fields,k,a,b,x,y,leg=external):
    """The two charged scalar vertices keep the two Yukawas separately."""
    dg,dW = charged_parameters()
    tad = constants()[4]
    e,sw,w = weak.e,weak.sw,weak.w
    tree = Tree()
    info = [leg(q) for q in fields]
    common = 2*dg+dW/(k-w)
    value = (e/sw)**2/(2*(k-w))
    W,G = [sum(t[which][0] for t in info)/2 for which in (3,7)]
    tree.weak(value*product_current(a,b,x,y,0,0),common+W,G)
    # q dot J_L for each current, q = p1+p2 or p1-p3.
    first = (dot(a[0],b[1]),-dot(a[1],b[0]))
    second = (dot(x[1],y[0]),-dot(x[0],y[1]))
    for i,j in product((0,1),repeat=2):
        born = -value*first[i]*second[j]*info[i][0]*info[j+2][0]/w
        ew = common+W-dW/w-tad/(k-w)
        qcd = G
        for h in (i,j+2):
            target = info[h]
            ew += target[6]+(target[3][1]-target[3][0])/2
            qcd += target[8]+(target[7][1]-target[7][0])/2
        tree.weak(born,ew,qcd)
    return tree


@lru_cache(None)
def kinematics(group,beam,field,energy,cosine):
    labels = state(beam,field,group)
    masses = tuple(external(q)[0] for q in labels)
    E,c = mp.mpf(energy),mp.mpf(cosine)
    m,n,f,g = masses
    e1 = (E**2+m*m-n*n)/(2*E)
    e3 = (E**2+f*f-g*g)/(2*E)
    energies = (e1,E-e1,e3,E-e3)
    p = mp.sqrt(e1*e1-m*m)
    q = mp.sqrt(e3*e3-f*f)
    t = m*m+f*f-2*(e1*e3-p*q*c)
    U = [mp.sqrt(a+b) for a,b in zip(energies,(p,p,q,q))]
    big_small = [(r,v/r) for r,v in zip(U,masses)]
    C,S = mp.sqrt((1+c)/2),mp.sqrt((1-c)/2)
    return labels,E**2,t,big_small,C,S


@lru_cache(None)
def projected(group,beam,field,energy,cosine,spin):
    labels,s,t,factors,C,S = kinematics(group,beam,field,energy,cosine)
    a,b,x,y = [spinor(h,i%2,*((1,0) if i<2 else (C,S)),*factors[i])
               for i,h in enumerate(spin)]
    singlet,octet = Tree(),Tree()
    if group=='charged':
        direct = charged(labels,s,b,a,x,y)
    else:
        direct = neutral(beam,field,s,b,a,x,y)
    singlet.add(direct,1,0)
    octet.add(direct,0,1)
    if group in ('partners','elastic'):
        if group=='elastic':
            cross = neutral(beam,beam,t,x,a,b,y)
        else:
            cross = charged((beam,field,beam,field),t,x,a,b,y)
        # Subtract the crossed fermion ordering and project onto
        # 1 = delta_21 delta_34 and 8 = T^a_21 T^a_34.
        singlet.add(cross,-THIRD,-4*THIRD**2)
        octet.add(cross,-2,THIRD)
    return singlet,octet


@lru_cache(None)
def interference(group,beam,field,energy,cosine,spin):
    trees = projected(group,beam,field,energy,cosine,spin)
    return interference_terms(trees)


def interference_terms(trees):
    born = [0]*3
    ct = [Terms() for _ in range(4)]
    rational = [0]*4
    for k,tree in zip((9,2),trees):
        E,G = tree.ew,tree.gg
        born[0] += k*E**2
        born[1] += k*2*E*G
        born[2] += k*G**2
        for i,B in enumerate((E,G)):
            for j,V in enumerate((tree.dEW,tree.dQonE+tree.dEonQ,tree.dGG)):
                ct[i+j] += V*(2*k*B)
            rational[i+2] += tree.rational*(2*k*B)
    return born,ct,rational


def shifts_for(group,beam,field,energy,cosine,spin,scale,missing):
    terms = interference(group,beam,field,energy,cosine,spin)
    return shift_terms(terms,scale,missing)


def shift_terms(terms,scale,missing):
    born,ct,rational = terms
    shifts = []
    for i,t in enumerate(ct):
        p = t.uv+t.ir
        # Six active flavors in MSbar, no decoupling subtraction.
        beta = 0 if i<2 else (i-1)*BETA*born[i-1]
        shifts.append((float(p-beta),float(mp.re(t.finite)+p*mp.log(scale**2)),
                       float(mp.im(t.finite)),float(rational[i]*missing)))
    return tuple(map(float,born)),shifts


@lru_cache(None)
def soft_factors(group,beam,field,energy,cosine):
    labels,s,t,*_ = kinematics(group,beam,field,energy,cosine)
    m = [external(q)[0] for q in labels]
    charge = [sgn*external(q)[1] for sgn,q in zip((-1,1,1,-1),labels)]
    u = sum(v*v for v in m)-s-t
    def cusp(i,j,k):
        z = (k-m[i]**2-m[j]**2)/(2*m[i]*m[j])
        x = mp.acosh(z if k==s else -z)
        return (x-1j*mp.pi*(k==s))/mp.tanh(x)-1
    sums = []
    qed = 0
    for k,pairs in ((s,((0,1),(2,3))),(t,((0,2),(1,3))),(u,((0,3),(1,2)))):
        total = 0
        for i,j in pairs:
            F = cusp(i,j,k)
            total += F
            qed -= charge[i]*charge[j]*F
        sums.append(total)
    direct,same,opposite = sums
    # Minus the color dipole matrices in the (1,8) basis.
    return tuple(map(complex,(weak.e**2*qed/(4*mp.pi**2),
            g2/(4*mp.pi**2)*4*direct/3,
            g2/(4*mp.pi**2)*(same-opposite),
            g2/(4*mp.pi**2)*(-direct/6+7*same/6+opposite/3))))


def prediction(group,beam,field,energy,cosine,spin):
    singlet,octet = projected(group,beam,field,energy,cosine,spin)
    a,b,c,d = soft_factors(group,beam,field,energy,cosine)
    return project_poles(singlet,octet,a,b,c,d)


def project_poles(singlet,octet,a,b,c,d):
    rows = [0j]*4
    tree = [(float(singlet.ew),float(octet.ew)),
            (float(singlet.gg),float(octet.gg))]
    for i,(s,o) in enumerate(tree):
        for j,(u,v) in enumerate(tree):
            rows[i+j] += (9*s*u+2*o*v)*a
            rows[i+j+1] += 9*s*u*b+2*(s*v+o*u)*c+2*o*v*d
    return rows
