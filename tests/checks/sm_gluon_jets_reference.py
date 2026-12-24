"""Independent massive two-quark reference with one or two tagged gluons.

The hard matrix elements and all reduced Born weights are from MG5.
The rates are partonic, with two invariant-mass slicing parameters.
This is a cross-check of the measurement, not the native MadFKS run.
"""
import csv
from functools import lru_cache
from itertools import combinations
from math import asinh, isclose, atan2, fsum, hypot, isfinite, log, pi, sqrt
import numpy as np

import sm_gluon_reference as beam


def quark(label):
    return label.lower() in tuple('udcsbt')


def pt(p):
    return hypot(p[1],p[2])


def transfer(legs,P,minimum):
    """Exclude crossed EW-quark resonances and their tails before clustering."""
    def ew(x):
        return x in ('W+','W-','Z','h')
    for i in (0,1):
        for j in (2,3):
            if ((quark(legs[i]) and ew(legs[j])) or (ew(legs[i]) and quark(legs[j]))):
                q=P[i]-P[j]
                if q[0]**2+minimum**2>=q[1:]@q[1:]:
                    return False
    return True


def mass_squared(p):
    return p[0]**2-p[1:]@p[1:]


def cluster(parts,radius):
    """Longitudinally invariant anti-kT in true rapidity and azimuth."""
    active=list(parts)
    jets=[]
    while active:
        d=[]
        y=[]
        for p,_ in active:
            k=pt(p)
            y.append(asinh(p[3]/sqrt(max(1.e-100,k*k+mass_squared(p)))))
            d.append(1/max(k*k,1.e-100))
        i=min(range(len(d)),key=d.__getitem__)
        best,choice=d[i],(i,None)
        for i,j in combinations(range(len(active)),2):
            a,b=active[i][0],active[j][0]
            angle=atan2(a[1]*b[2]-a[2]*b[1],a[1]*b[1]+a[2]*b[2])
            distance=min(d[i],d[j])*((y[i]-y[j])**2+angle**2)/radius**2
            if distance<best:
                best,choice=distance,(i,j)
        i,j=choice
        if j is None:
            jets.append(active.pop(i))
        else:
            p,tag=active.pop(j)
            a,b=active[i]
            active[i]=(a+p,b or tag)
    return jets


def angle(a,b):
    """Rotation-free boost to the rest frame of the two selected tags."""
    E=a[0]+b[0]
    p=a[1:]+b[1:]
    M=sqrt(max(0.,E*E-p@p))
    if not M:
        return None
    k=a[1:]+p*((a[1:]@p)/(E+M)-a[0])/M
    n=float(np.linalg.norm(k))
    return k[2]/n if n>0 else None


def accepts(data,P):
    legs=data['legs']
    if not transfer(legs,P,data['minimum_transfer_GeV']):
        return False
    parts=[(P[4],False)]
    tags=[]
    for i in (2,3):
        field=legs[i]
        if quark(field) or field=='G':
            parts.append((P[i],quark(field)))
        elif field=='A' and 2*P[i,0]<=data['maximum_radiated_fraction']*data['energy_GeV']:
            return False
        else:
            tags.append(P[i])
    jets=[(p,tag) for p,tag in cluster(parts,data['jet_radius']) if pt(p)>data['tag_pt_GeV']]
    if len(tags)+len(jets)!=2:
        return False
    if any(tag for _,tag in parts) and not any(tag for _,tag in jets):
        return False
    tags.extend(p for p,_ in jets)
    z=angle(*tags)
    return z is not None and abs(z)<data['abs_cos_max']


@lru_cache(None)
def beam_grid():
    return np.polynomial.legendre.leggauss(64)


def initial(data,z,p,tree,ref):
    """MS-bar finite convolution, including the massive partonic flux."""
    if data['legs'][0]!='G':
        return 0.
    if data['legs'][2]!='G' or data['legs'][1]!=data['legs'][3]:
        raise ValueError('Expected an elastic gluon-quark beam')
    s=data['energy_GeV']**2
    m=data['masses'][1]
    scale=data['model']['scale']
    k=data['tag_pt_GeV']/sqrt(1-z*z)
    # For a reduced CM energy M the transverse momentum cut becomes
    # (M^2-m^2)/(2 M)>k. The gluon carries fraction x of the incident beam.
    lo=((hypot(k,m)+k)**2-m*m)/(s-m*m)
    hi=1-data['soft_slicing']*s/(s-m*m)
    if lo>=hi:
        return 0.
    a,b=log(lo/(1-lo)),log(hi/(1-hi))
    nodes,w=beam_grid()
    x=1/(1+np.exp(-(.5*(a+b)+.5*(b-a)*nodes)))
    loss=(1-x)*(s-m*m)/s
    axes=p/np.linalg.norm(p,axis=1)[:,None]
    reduced=beam.reduced(data,loss,axes)
    values=ref.sample_mg(tree,reduced)
    # dx=x(1-x) d logit(x). The reduced flux ratio is s/M^2.
    density=(x*x+(1-x)**2+(x*(1-x))**2)/(1-loss)
    coefficient=3*data['model']['alpha_s']/pi
    kernel=np.log(data['collinear_slicing']*(1-x)*s/scale**2)
    return coefficient*.5*(b-a)*float(w@(density*values*kernel))


def resolved(data,P,gluons):
    """Cut all singular pairs, including a hard gluon parallel to the beam."""
    Q=data['energy_GeV']
    if any(2*P[i,0]<=Q*data['soft_slicing'] for i in gluons):
        return False
    legs=([0] if data['legs'][0]=='G' else [])+gluons
    for i,j in combinations(legs,2):
        u=P[i,1:]/P[i,0]-P[j,1:]/P[j,0]
        if (u@u)*P[i,0]*P[j,0]<=data['collinear_slicing']*Q*Q:
            return False
    return accepts(data,P)


def axes_at(z):
    x=sqrt(max(0.,1-z*z))
    return np.array([[0.,0.,1.],[0.,0.,-1.],[x,0.,z],[-x,0.,-z]])


def axes_for(P,i):
    """Reconstruct the other two directions for any emitted-gluon choice."""
    first=next(k for k in (2,3,4) if k!=i)
    a=P[first]
    b=P[9-first-i]
    q=a+b
    M=sqrt(mass_squared(q))
    k=a[1:]+q[1:]*((a[1:]@q[1:])/(q[0]+M)-a[0])/M
    n=k/np.linalg.norm(k)
    # If the emitted leg had occupied slot 3, the remaining quark or
    # EW boson in slot 4 must be the second tag in this representation.
    if i==2:
        n=-n
    return np.array([[0.,0.,1.],[0.,0.,-1.],n,-n])


def hard(data,folder,count,rng,ref):
    """Integrate the full oriented three-body phase space after cuts.

    Choose the fifth leg to generate the event and divide by the sum
    of generation densities over indistinguishable gluons. Each of the
    choices has the same integral. This also accounts for the extra
    gluon factorial relative to the Born phase space.
    """
    Q=data['energy_GeV']
    m=data['masses']
    gluons=[i for i in (2,3) if data['legs'][i]=='G']+[4]
    colored=[i for i,t in enumerate(data['legs']) if quark(t) or t=='G']
    E,p=ref.born(data,0.)
    norm=np.linalg.norm(p,axis=1)
    # Draw a mixture of isotropic and logarithmic cones about each
    # colored axis. The smooth density is positive over the full sphere.
    alpha=np.array([data['collinear_slicing'] if not m[i] else
                    m[i]**2/(norm[i]*(E[i]+norm[i])) for i in colored])
    width=np.log1p(2/alpha)
    n=len(colored)+1
    low=data['soft_slicing']
    span=log((1-((m[2]+m[3])/Q)**2)/low)
    x=low*np.exp(span*(np.arange(count)+rng.random(count))/count)
    z=rng.uniform(-1,1,count)
    u=rng.random(count)
    cone=rng.integers(n,size=count)
    t=2*u
    which=np.zeros(count,dtype=int)
    for j,i in enumerate(colored):
        select=(cone==j)
        t[select]=alpha[j]*np.expm1(width[j]*u[select])
        which[select]=i
    phi=rng.uniform(0,2*pi,count)
    rotated=np.array([axes_at(c) for c in z])
    axes=rotated[np.arange(count),which]
    y=np.array([0.,1.,0.])
    direction=((1-t)[:,None]*axes+np.sqrt(t*(2-t))[:,None]*
               (np.cos(phi)[:,None]*y+np.sin(phi)[:,None]*np.cross(axes,y)))
    # Construct recoiling daughter momenta by boosting the two-body
    # kinematics along the direction opposite to the selected gluon.
    M=Q*np.sqrt(1-x)
    k=x*Q/2
    d=np.sqrt((M*M-(m[2]+m[3])**2)*(M*M-(m[2]-m[3])**2))/(2*M)
    P=np.zeros((count,5,4))
    P[:,:2,0],P[:,:2,1:]=E[:2],p[:2]
    P[:,4,0],P[:,4,1:]=k,k[:,None]*direction
    for i in (2,3):
        en=np.hypot(m[i],d)
        proj=d*np.sum(direction*rotated[:,i],axis=1)
        P[:,i,0]=((Q-k)*en-k*proj)/M
        P[:,i,1:]=d[:,None]*rotated[:,i]+(k/M*(k*proj/(Q-k+M)-en))[:,None]*direction
    selected=[]
    weights=[]
    for event in P:
        if not resolved(data,event,gluons):
            continue
        denominator=0.
        for i in gluons:
            dirs=axes_for(event,i)
            r=event[i]
            q=r[1:]/r[0]
            tt=.5*np.sum((dirs[colored]-q)**2,axis=1)
            density=(1+np.sum(2/(width*(alpha+tt))))/n
            mass=sqrt(Q*(Q-2*r[0]))
            momentum=ref.momentum(mass,*m[2:])
            jacobian=(r[0]/(2*pi))**2*(Q/mass)*momentum/norm[2]
            denominator+=density/(span*jacobian)
        selected.append(event)
        weights.append(1/denominator)
    if not selected:
        return 0.
    values=ref.sample_mg(folder,np.array(selected))
    # The reference flux multiplies the Born angular acceptance.
    # The hard term was sampled over the entire angular interval.
    return float(values@weights)/(count*data['abs_cos_max'])


def integrate(data,rows,work,samples,seed,output,ref):
    Q,cut=data['energy_GeV'],data['abs_cos_max']
    m=data['masses']
    if (not 0<data['collinear_slicing']<data['soft_slicing']<1
            or not 0<data['jet_radius']<pi or data['tag_pt_GeV']<=0
            or data['minimum_transfer_GeV']!=data['tag_pt_GeV']):
        raise ValueError('Invalid final-gluon jet or slicing settings')
    # With this restriction the massive photon-veto integral has the
    # ordinary central two-body selection for its entire allowed recoil.
    M=Q*sqrt(1-data['maximum_radiated_fraction'])
    k=ref.momentum(M,*m[2:])
    boost=(Q*Q-M*M)/(2*M)
    if k*sqrt(1-cut*cut)-boost<=data['tag_pt_GeV']:
        raise ValueError('A hard tag can leave the jet selection inside the photon veto')
    # Photon recoil uses the massive veto formula only if the new
    # transfer condition cannot remove an event within that veto.
    from sm_measurement import transfer_interval
    for i in (0,1):
        for j in (2,3):
            labels={data['legs'][i],data['legs'][j]}
            if labels.intersection(('W+','W-','Z','h')) and any(map(quark,labels)):
                high=transfer_interval(Q,cut,data['maximum_radiated_fraction'],
                                       m[i],m[1-i],m[j],m[5-j])[1]
                if high>=-data['minimum_transfer_GeV']**2:
                    raise ValueError('Massive transfer selection can enter the photon recoil window')
    tree=ref.build_tree(data,'') if data['legs'][0]=='G' else None
    rng=np.random.default_rng(seed)
    flux=389379338.*cut/(16*pi*Q*Q)*ref.momentum(Q,*m[2:])/ref.momentum(Q,*m[:2])
    if data['legs'][2:]==['G','G']:
        flux/=2
    result=[]
    with (output/'integrand.csv').open('x') as f, (output/'jet_terms.csv').open('x') as t:
        parts=csv.writer(t,lineterminator='\n')
        parts.writerow('cosine ew_soft qcd_soft_jet ew_remainder beam_convolution hard_gluon'.split())
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('cosine born virtual pole soft integrated_pole remainder weight'.split())
        for i,row in enumerate(rows):
            z=float(row['cosine'])
            if not (isclose(float(row['energy']),Q) and
                    isclose(float(row['mu']),data['model']['scale']) and
                    i//2<=len(rows)*(1+z/cut)/4<i//2+1):
                raise ValueError('Inconsistent virtual event')
            E,p=ref.born(data,z)
            b=float(row['born'])
            virt=float(row['ew_finite'])+float(row['qcd_finite'])
            pole=float(row['ew_single'])+float(row['qcd_single'])
            pairs=list(ref.weights(data,row,'A'))
            f1,f0=ref.massive_soft(data,pairs,E,p)
            g1,g0=beam.integrated(data,row,E,p,ref)
            if not (abs(f1+float(row['ew_single']))<1.e-7*b and
                    abs(g1+float(row['qcd_single']))<1.e-7*b):
                raise ValueError('Uncancelled jet single pole at '+str(z))
            photon=ref.remainder(data,pairs,E,p,work['A'],rng,samples)
            convolution=initial(data,z,p,tree,ref)
            gluon=hard(data,work['G'],samples,rng,ref)
            rem=photon+convolution+gluon
            parts.writerow([z,f0,g0,photon,convolution,gluon])
            total=b+virt+f0+g0+rem
            if not isfinite(total):
                raise ValueError('Nonfinite real or virtual jet matrix element')
            result.append(flux*total)
            writer.writerow([z,b,virt,pole,f0+g0,f1+g1,rem,total])
    err=sqrt(fsum((a-b)**2 for a,b in zip(result[::2],result[1::2])))/len(result)
    return fsum(result)/len(result),err
