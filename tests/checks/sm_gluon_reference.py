"""Independent fixed-energy beam subtraction for two quarks and incident gluons.

Called by sm-radiation-reference.py. The virtual, Born and real functions
come from independent MadLoop and MadGraph runs. No HEPCAT weights enter.
"""
import csv
import math
from math import pi, sqrt, log, acosh, asinh, tanh
import numpy as np


def integrated(data, row, E, p, ref):
    """Single and double poles, soft finite term and MSbar endpoint."""
    scale = data['model']['scale']
    gs = data['model']['alpha_s']/pi
    m = data['masses']
    jets = data.get('final_gluon',False)
    # The massive-pair integral is also used for photons. Give it
    # the gluon boundary without changing the independent photon veto.
    soft_data = dict(data, maximum_radiated_fraction=data['soft_slicing']) if jets else data
    cut = data['energy_GeV']*soft_data['maximum_radiated_fraction']
    L = log(cut/scale)
    norm = float(row['born'])
    ir = ir2 = finite = 0.
    for i,j,w in ref.weights(data,row,'G'):
        # A quark may be a beam. Classify each dipole by its masses.
        if m[i]>0 and m[j]>0:
            a,b = ref.massive_soft(soft_data,[(i,j,w)],E,p)
            ir += a
            finite += b
        elif m[i]==0 and m[j]==0:
            ir2 += w
            # The angle matters for a beam-jet pair. Integrate the
            # dilogarithm directly so this reference needs no SciPy.
            r = (1-p[i]@p[j]/(E[i]*E[j]))/2 if jets else 1.
            ang = 2*L+log(r)
            t = (ref.nodes+1)/2
            li2 = -.5*(ref.gw@(np.log1p(-(1-r)*t)/t)) if r!=1 else 0.
            ir -= w*ang
            finite += w*(.5*ang**2+li2-pi**2/6)
        else:
            if m[i]>0:
                i,j=j,i
            ir2 += w/2
            d = (E[j]-p[i]@p[j]/E[i])/m[j]
            ir += w*(.5-log(d)-L)
            # Integrate the angular slope in the variable log(1+2 r u.n)/2.
            t = (ref.nodes+1)*25
            y = np.arccosh(np.maximum(1.,E[j]/m[j]*np.exp(-t)+np.sinh(t)/d))
            tail = np.where(y<1e-6,1+y*y/3,y/np.maximum(1e-30,np.tanh(y)))-t+log(d)
            rapidity = asinh(np.linalg.norm(p[j])/m[j])
            finite += w*((L+log(d))**2-L+rapidity/tanh(rapidity)
                         -50*(ref.gw@tail)+pi**2/12)
    for i,label in enumerate(data['legs'][:2]):
        if label=='G':
            if cut>=2*E[i]:
                raise ValueError('Real fraction exceeds initial gluon energy')
            ir += gs*norm*(11/4+3*log(cut/(2*E[i])))
    if jets:
        # The collinear pair carries the energy of the parent gluon.
        # The soft boundary relative to that leg differs from the CM
        # energy fraction for massive recoil.
        lc = log(data['collinear_slicing']*(data['energy_GeV']/scale)**2)
        for i in (2,3):
            if data['legs'][i]=='G':
                ld = log(cut/(2*E[i]))
                endpoint = 11/4+3*ld
                ir += gs*norm*endpoint
                finite += gs*norm*(1.5*(67/18-pi**2/3-ld**2)-lc*endpoint)
    if not abs(ir2+float(row['qcd_double']))<1.e-7*norm:
        raise ValueError('Independent double pole cancellation failed')
    return ir,finite


def events(data, E, p, axes, x, direction):
    """Boost the two tagged particles together to balance the emitted gluon."""
    m = data['masses']
    Q = data['energy_GeV']
    k = x*Q/2
    M = Q*np.sqrt(1-x)
    pp = np.sqrt((M*M-(m[2]+m[3])**2)*(M*M-(m[2]-m[3])**2))/(2*M)
    out = np.zeros((len(x),5,4))
    out[:,:2,0],out[:,:2,1:] = E[:2],p[:2]
    out[:,4,0],out[:,4,1:] = k,k[:,None]*direction
    for i in [2,3]:
        e = np.hypot(pp,m[i])
        proj = pp*(direction@axes[i])
        out[:,i,0] = ((Q-k)*e-k*proj)/M
        out[:,i,1:] = (pp[:,None]*axes[i]+direction*
                        (k/M*(k*proj/(Q-k+M)-e))[:,None])
    if np.max(np.abs(out[:,:2].sum(axis=1)-out[:,2:].sum(axis=1)))>1.e-11*Q:
        raise ValueError('Invalid real recoil')
    return out,(Q/M)*pp/np.linalg.norm(p[2])


def reduced(data, x, axes):
    """Evaluate the native four-point tree in the reduced beam CM."""
    m = data['masses']
    M = data['energy_GeV']*np.sqrt(1-x)
    P = np.zeros((len(x),4,4))
    for j in [0,2]:
        d = np.sqrt((M*M-(m[j]+m[j+1])**2)*(M*M-(m[j]-m[j+1])**2))/(2*M)
        for i in [j,j+1]:
            P[:,i,0],P[:,i,1:] = np.hypot(m[i],d),d[:,None]*axes[i]
    return P


def remainder(data, row, E, p, hard, born, rng, n, ref):
    """Sample one isotropic and two massive cones, with rotated partners."""
    m = np.asarray(data['masses'])
    norm = np.linalg.norm(p,axis=1)
    axes = p/norm[:,None]
    gs = data['model']['alpha_s']/pi
    scale = data['model']['scale']
    Q = data['energy_GeV']
    beams = [i for i,c in enumerate(data['legs'][:2]) if c=='G']
    w = (np.arange(n)+rng.random(n))/n
    rng.shuffle(w)
    x = w*data['maximum_radiated_fraction']
    quarks = [i for i,c in enumerate(data['legs']) if c.lower() in tuple('udcsbt')]
    if len(quarks)!=2 or min(m[quarks])<=0:
        raise ValueError('Expected two massive quark legs')
    # Keep the original gV -> q qbar axis order and isotropic component.
    flat = 0 if 1 in quarks else 1
    r = np.array([flat,*quarks])[rng.integers(0,3,size=n)]
    u = rng.random(n)
    phi = rng.uniform(0.,2*pi,n)
    t = 2*u
    for i in quarks:
        y = asinh(norm[i]/m[i])
        t[r==i] = np.expm1(2*y*u[r==i])*(m[i]**2/(E[i]+norm[i]))/norm[i]
    a,b = axes[r],np.array([0.,1.,0.])
    v = ((1-t)[:,None]*a+np.sqrt(t*(2-t))[:,None]*
         (np.cos(phi)[:,None]*b+np.sin(phi)[:,None]*np.cross(a,b)))
    # Sample the full collinear kernel in the same normalization as
    # the real weights. The soft endpoint has already been included.
    tree = ref.sample_mg(born,reduced(data,x,axes))
    denominator = np.zeros(n)
    result = np.zeros(n)
    for turn in range(4):
        P,J = events(data,E,p,axes,x,v)
        if turn==0:
            z = 1-x*Q/(2*E[beams[0]])
            split = z/(1-z)+(1-z)/z+z*(1-z)
            delta = 3*gs*((1-z)*split*tree*J/z-float(row['born']))
        real = ref.sample_mg(hard,P)*J*(x*Q/(4*pi))**2
        dn = [m[i]**2/(E[i]+norm[i])+norm[i]/2*np.sum((axes[i]-v)**2,axis=1) for i in range(4)]
        for i,j,S in ref.weights(data,row,'G'):
            real -= S*(2*(E[i]*E[j]-p[i]@p[j])/(dn[i]*dn[j])-(m[i]/dn[i])**2-(m[j]/dn[j])**2)
        for i in beams:
            real -= 2*E[i]*delta/dn[i]
        result += real
        denominator += (1+sum(norm[i]/(asinh(norm[i]/m[i])*dn[i]) for i in quarks))/3
        v = v[:,[1,0,2]]*[-1,1,1]
    return float(np.mean((result/denominator+len(beams)*delta*2*np.log(x*Q/scale))/w))


def integrate(data, rows, work, samples, seed, output, ref):
    if data.get('final_gluon'):
        import sm_gluon_jets_reference
        return sm_gluon_jets_reference.integrate(data,rows,work,samples,seed,output,ref)
    tree = ref.build_tree(data,'')
    rng = np.random.default_rng(seed)
    m = data['masses']
    Q,cut = data['energy_GeV'],data['abs_cos_max']
    flux = (389379338.*cut/(16*pi*Q*Q)*
            ref.momentum(Q,*m[2:])/ref.momentum(Q,*m[:2]))
    result = []
    with (output/'integrand.csv').open('x') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow('cosine born virtual pole soft integrated_pole remainder weight'.split())
        for i,row in enumerate(rows):
            z = float(row['cosine'])
            if not (math.isclose(float(row['energy']),Q) and
                    math.isclose(float(row['mu']),data['model']['scale']) and
                    i//2<=len(rows)*(1+z/cut)/4<i//2+1):
                raise ValueError('Inconsistent virtual event')
            E,p = ref.born(data,z)
            born = float(row['born'])
            virt = float(row['ew_finite'])+float(row['qcd_finite'])
            pole = float(row['ew_single'])+float(row['qcd_single'])
            pairs = list(ref.weights(data,row,'A'))
            f1,f0 = ref.massive_soft(data,pairs,E,p)
            g1,g0 = integrated(data,row,E,p,ref)
            if not (abs(f1+float(row['ew_single']))<1.e-7*born and
                    abs(g1+float(row['qcd_single']))<1.e-7*born):
                raise ValueError(f'Uncancelled single pole at {z}')
            hard = (ref.remainder(data,pairs,E,p,work['A'],rng,samples)+
                    remainder(data,row,E,p,work['G'],tree,rng,samples,ref))
            total = born+virt+f0+g0+hard
            if not math.isfinite(total):
                raise ValueError('Nonfinite real or virtual matrix element')
            result.append(flux*total)
            writer.writerow([z,born,virt,pole,f0+g0,f1+g1,hard,total])
            f.flush()
    err = sqrt(sum((a-b)**2 for a,b in zip(result[::2],result[1::2])))/len(result)
    return math.fsum(result)/len(result),err
