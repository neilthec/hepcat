"""Independent on-shell variations for neutral bosons into one fermion pair."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
for folder in ('quark-pair-madloop','charged-pair-full-madloop'):
    sys.path.insert(0,str(HERE.parent/folder))
from currents import portal,weak,mp,constants,shifts
from quark_terms import external,spinor,dot

Terms = weak.Terms
Z,H,V = weak.z,weak.h,weak.vev
g = weak.e/(weak.sw*weak.cw)
ZERO = Terms()
I = (1,0,0,1)


def act(m,u):
    a,b,c,d = m
    return a*u[0]+b*u[1],c*u[0]+d*u[1]


def block(x,i):
    # The third entry is the imaginary part of the y component.
    t,a,b,c = x
    s = 1-2*i
    return t+s*c,s*(a+b),s*(a-b),t-s*c


def contract(x,y):
    return x[0]*y[0]-x[1]*y[1]+x[2]*y[2]-x[3]*y[3]


@lru_cache(None)
def frame(process,energy,cosine,h1,h2):
    E = mp.mpf(energy)
    mass = dict(A=0,Z=weak.mz,h=weak.mh)
    a,b = (mass[q] for q in process)
    e = (E*E+a*a-b*b)/(2*E)
    k = mp.sqrt(e*e-a*a)
    def pol(p,m,h,sign):
        if h:
            return 0,-h/mp.sqrt(2),-sign/mp.sqrt(2),0
        return (k/m,0,0,sign*p/m) if m else (0,0,0,0)
    z = mp.mpf(cosine)
    return (E,e,k,z,mp.sqrt(1-z*z),(pol(e,a,h1,1),pol(E-e,b,h2,-1)))


@lru_cache(None)
def external_data(field,sector,scheme):
    if field.startswith('n'):
        return 0,0,(mp.mpf('.5'),0),(portal.neutrino_field(field),ZERO),ZERO,ZERO
    m,Q,A,residue,dm,chi,_,qres,qm = external(field)
    if sector=='qcd':
        return m,Q,A,qres,qm,qm
    if field=='t' and scheme!='physical':
        dm,left,right = shifts.field_shifts(field,'EW')
        mass,left_f,right_f = weak.external(field,'F')
        transfer = ZERO
        if scheme=='complex':
            def complete(x,z):
                return x+Terms(0,0,1j*mp.im(z.finite))
            dm = complete(dm,mass/m)
            left = complete(left,left_f)
            right = complete(right,right_f)
        elif scheme=='linear':
            # The background (longitudinal) current uses chiral weights.
            # The linear-gauge scalar couples to the mean field residue.
            diff = (right_f.finite-left_f.finite)/2
            transfer = Terms(0,0,1j*mp.im(mass.finite/m+sum(A)*diff/(A[0]-A[1])))
        elif scheme!='raw':
            raise ValueError('Unknown pole scheme')
        return m,Q,A,(left,right),dm,dm+transfer
    return m,Q,A,residue,dm,chi


@lru_cache(None)
def varied_inputs(sector):
    if sector=='qcd':
        return (ZERO,)*9
    de,ds2,dz,dh,dt,dv,pref = constants()
    base,extra = shifts.vector_common()
    wave_h = shifts.scalar_common()+dv
    za = weak.Bosons(weak.mz,weak.mw,weak.mh,4*mp.pi/weak.e**2).counterterms()['dZ_ZA']/2
    return dz,dh,dt,dv,pref/2,base,extra,wave_h,za


@lru_cache(None)
def amplitude(process,field,energy,cosine,spin,sector,scheme="physical"):
    """Return the Born term and its one-loop variation, at fixed kinematics."""
    m = external_data(field,sector,scheme)[0]
    s = mp.mpf(energy)**2
    h1,h2,h3,h4 = spin
    E,E1,k,c,r,eps = frame(process,energy,cosine,h1,h2)
    p = mp.sqrt(s/4-m*m)
    big = mp.sqrt(E/2+p)
    C,S = mp.sqrt((1+c)/2),mp.sqrt((1-c)/2)
    x = spinor(h3,False,C,S,big,m/big)
    y = spinor(h4,True,C,S,big,m/big)
    current = E,0,0,0
    momenta = ((E/2-E1,p*r,0,p*c-k),(E1-E/2,p*r,0,p*c+k))
    return variation(process,field,sector,scheme,current,eps,x,y,momenta)


def variation(process,field,sector,scheme,current,eps,x,y,momenta):
    """Vary the two neutral external insertions for any physical crossing.

    current is the sum of the two incoming boson momenta. momenta is
    ordered by the insertion adjacent to the row spinor x.
    """
    m,Q,A,residue,dm,chi = external_data(field,sector,scheme)
    dz,dh,dt,dv,dg,base,extra,wave_h,za = varied_inputs(sector)
    wave_z = base-dg
    s = contract(current,current)
    born,var = 0,ZERO

    def vertex(a,i):
        q = process[a]
        if q=='h':
            return 1-i,I,m/V,(dm-dv+wave_h)*(m/V)
        if q=='A':
            # Thomson charge and photon residue cancel on a right current.
            return i,block(eps[a],i),weak.e*Q,za*g*(A[i]+Q*weak.sw**2)
        return i,block(eps[a],i),g*A[i],g*(A[i]*base+Q*extra)

    # Both orders of the two neutral fields along the open line.
    for a in (0,1):
        P = momenta[a]
        den = contract(P,P)-m*m
        for i,j in product((0,1),repeat=2):
            u,ea,ca,da = vertex(a,i)
            v,eb,cb,db = vertex(1-a,j)
            z = act(eb,y[j])
            flip = u!=v
            z = (m*z[0],m*z[1]) if flip else act(block(P,1-u),z)
            weight = -dot(x[i],act(ea,z))/den
            B = ca*cb*weight
            fields = (residue[i]+residue[j])/2
            born += B
            var += B*(fields+dm*(int(flip)+2*m*m/den))+(da*cb+db*ca)*weight

    # Use the metric and its scalar complement in the same linear gauge
    # as MadLoop. Differentiate them separately before adding the two.
    if process in ('ZZ','AZ','ZA','hh'):
        scalar = dot(x[0],y[1])+dot(x[1],y[0])
        weight = scalar*m/(V**2*(s-H))
        corr = dm-2*dv+(residue[0]+residue[1])/2+dh/(s-H)
        if process=='hh':
            b = -3*H*weight
            born += b
            var += b*(corr+(dh+dt)/H+2*wave_h)
        else:
            b = 2*Z*contract(*eps)*weight
            if process in ('AZ','ZA'):
                var += b*za
            else:
                born += b
                var += b*(corr+dz/Z+2*wave_z)
    if process in ('Zh','Ah','hZ','hA'):
        vector = eps[int(process[0]=='h')]
        for i in (0,1):
            b = -2*Z*g*A[i]*dot(x[i],act(block(vector,i),y[i]))/(V*(s-Z))
            if 'A' in process:
                var += b*za
            else:
                born += b
                var += b*(residue[i]+dz/Z-dv+base+wave_h+dz/(s-Z))
                if sector=='ew' and A[i]:
                    var -= b*Q*constants()[1]/A[i]
        odd = dot(x[1],y[0])-dot(x[0],y[1])
        b = 2*g*(A[0]-A[1])*m*contract(current,vector)*odd/(V*(s-Z))
        if 'A' in process:
            var += b*za
        else:
            born += b
            var += b*(chi-dv+base+wave_h+(residue[0]+residue[1])/2+(dz-dt)/(s-Z))
    return born,var
