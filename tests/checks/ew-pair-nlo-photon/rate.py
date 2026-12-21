"""Integrate MadLoop and MadGraph radiation at physical charged-fermion masses."""
import csv
import itertools
import math
import subprocess
import sys
from pathlib import Path
import mpmath as mp
import numpy as np

sys.dont_write_bytecode=True
from prepare import codes, inputs, mg, ordinary

mp.mp.dps=42
pb=389379338
M=mp.mpf
energies=(400,500,750)

def rule(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return list(zip((x+1)/2,w/2))

def angular(n,e,inputs):
    # Resolve forward logarithms with an exponential grid on each half.
    x=(2*inputs['Me']/e)**2
    y=(2*inputs['MT']/e)**2
    beta=math.sqrt((1-x)*(1-y))
    shift=(x+y-x*y)/(beta*(1+beta))
    span=math.log1p(1/shift)
    return [(sign*(1-shift*math.expm1(t*span)),w*shift*span*math.exp(t*span))
            for t,w in rule(n) for sign in (-1,1)]

def soft(energy,minmass,label,n):
    # Pairwise Feynman parameters for the d-dimensional photon angles.
    # With x=exp(t)/(1+exp(t)) the collinear endpoints become smooth.
    data=inputs(label)
    charge=codes[label][2]
    charges=(1.,-1.,charge,-charge)
    ri=(2*data['Me']/energy)**2
    rf=(2*data['MT']/energy)**2
    ru=(ri,ri,rf,rf)
    radiative=1-(minmass/energy)**2
    k=energy*radiative/2
    scale=np.log(2*k/data['MU_R'])
    t,w=np.array([(t*3+j,w*3) for j in range(-78,78,3) for t,w in rule(n)]).T
    x=np.exp(t)
    def pair(i,j,u):
        if i==j:
            D=ru[i]
            kernel=1.
        else:
            dv=math.sqrt((1-ru[i])*(1-ru[j]))
            z=1+dv if i//2==j//2 else 1-(-1)**(i+j)*dv*u
            den=ru[i]*x+ru[j]/x+2*z
            kernel=w*z/den
            D=den*x/(1+x)**2
        v=np.sqrt(np.clip(1-D,1e-40,1))
        y=np.arcsinh(v/np.sqrt(D))
        factor=-charges[i]*charges[j]*(1 if i==j else 2)/(np.pi*data['aEWM1'])
        return factor*np.array([np.sum(kernel),np.sum(kernel*(scale-y/v))])
    fixed=sum(pair(i,j,0) for i in range(4) for j in range(i,4) if i//2==j//2)
    return lambda u: fixed+2*(pair(0,2,u)+pair(0,3,u))

def integrate_virtual(label,n,mode):
    data=inputs(label)
    mg.physical.inputs=lambda:data
    output='neutral2' if label=='t' else 'virt'+label
    folder,=Path(output,'SubProcesses').glob('P*_*')
    mg.POINTS=[(e,u) for e in energies for u,w in angular(n,e,data)]
    rows=mg.scan(folder,data['Me'],0,mode=mode,probe='check_precision')
    result={}
    with open(f'virtual-{label}-{n}.csv','w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['energy','u','weight','born','double','pole','finite'])
        for energy in energies:
            nodes=angular(n,energy,data)
            gg=soft(energy,2*data['MT'] if label=='t' else 200,label,16 if mode==4 else 22)
            flux=pb/(32*np.pi*energy**2)*np.sqrt((1-(2*data['MT']/energy)**2)/(1-(2*data['Me']/energy)**2))
            accum=[]
            for (u,w),(_,e,angle,mu,b,d,p,v) in zip(nodes,[x for x in rows if x[1]==energy]):
                if e!=energy or u!=angle:
                    raise ArithmeticError("Reordered virtual sample")
                # The top validation helper always returns three colors.
                b,d,p,v=(t*codes[label][1]/3 for t in (b,d,p,v))
                writer.writerow([e,u,w,b,d,p,v])
                h,f=gg(u)
                if abs(p/b-h/2)>1.e-6 or abs(d)>1.e-10*b:
                    raise ArithmeticError(f'Massive soft pole at {label} {energy} {u}: {p/b} {h/2} {d}')
                accum.append(flux*w*np.array([b,d,p,v,h*b,f*b]))
            result[energy]=np.sum(accum,axis=0)
            print('virtual',label,energy,n,result[energy],flush=True)
    return result

def lagrange(den,offset):
    # Average even polynomials in u^2 divided by (1-den*u^2)^2.
    # Evaluate all powers with no cancellation near the collinear limits.
    nodes=[M(0),M('.25'),M('.75'),1-(1-den)*offset]
    mom=[mp.hyp2f1(2,j+M('.5'),j+M('1.5'),den)/(2*j+1) for j in range(4)]
    A=mp.matrix([[x**j for x in nodes] for j in range(4)])
    weights=mp.lu_solve(A,mp.matrix(mom))
    return [(s*mp.sqrt(x),w*(1-den*x)**2/(2 if x else 1))
            for x,w in zip(nodes,weights) for s in ((-1,1) if x else (1,))]

def integrate_real(label,energy,h,n,alt,minmass=200):
    data=inputs(label)
    mi,mf=[M(str(data[key])) for key in ('Me','MT')]
    a=mp.sqrt(1-(2*mi/energy)**2)
    limit=1-(2*mf/energy)**2
    maximum=limit if label=='t' else 1-(M(str(minmass))/energy)**2
    zgrid=lagrange(a*a,M('.25') if alt else M('.5'))
    count=4 if alt else 3
    phis=[(i+M('.25'))*2*mp.pi/count for i in range(count)]
    inputs_=[]
    params=[]
    for q,wq in rule(n):
        t=M(str(q))
        x=maximum*(1-t*t)
        r=x/limit
        b2=1-(2*mf/energy)**2/(1-x)
        cgrid=lagrange(b2,M('.125') if alt else M('.0625'))
        coeffs=[]
        for phi,(c,wc),(z,wz) in itertools.product(phis,cgrid,zgrid):
            coeffs.append(wc*wz/count)
            inputs_.append(' '.join(map(str,(energy,r,c,z,phi)))+'\n')
        params.append((x,t,wq,mp.sqrt(b2),coeffs))
    folder,=Path('real'+label,'SubProcesses').glob('P*_*')
    run=subprocess.run(['./check'],cwd=folder,input=''.join(inputs_),text=True,
                       stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=True)
    values=[M(line.split()[1]) for line in run.stdout.splitlines() if line.startswith('RPHOTON')]
    if len(values)!=len(inputs_) or not all(mp.isfinite(y) and y>=0 for y in values):
        raise ArithmeticError('Incomplete radiation sample')
    answer=0
    start=0
    with open(f'real-{label}-{energy}-{n}.csv','w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['x','w_dx_over_x','x_dsigma_dx_pb','subtracted_pb'])
        for x,t,wq,b,coeffs in params:
            value=mp.fdot(values[start:start+len(coeffs)],coeffs)
            start+=len(coeffs)
            radiation=pb*codes[label][1]*x*x*b*value/(256*mp.pi**3*a)
            jac=2*maximum*t*wq/x
            answer+=jac*(radiation-h)
            writer.writerow([float(x),float(jac),float(radiation),float(radiation-h)])
    print('real',label,energy,n,float(answer),'last',float(radiation),h,flush=True)
    return float(answer)

def process(label,n,mode):
    virt=integrate_virtual(label,n,mode)
    for energy,(born,d,p,v,h,softfinite) in virt.items():
        rem=integrate_real(label,energy,h,n,mode==5)
        mi=format(2*inputs(label)['MT'],'.12g') if label=='t' else 200
        yield ['e'+label,energy,mi,ordinary['MU_R'],n,born,d,p,-h/2,v,softfinite,rem,rem+softfinite,
               born+v+rem+softfinite]

def collect():
    # Check quadrature convergence and cancellation of the real/virtual pole.
    combined=[]
    for label in 'tbm':
        with open('rates-'+label+'.csv') as stream:
            reader=csv.DictReader(stream)
            header=reader.fieldnames
            rows=list(reader)
        if len(rows)!=6:
            raise ArithmeticError('Expected all energies at both orders')
        for energy in energies:
            low,high=(r for r in rows if float(r['energy'])==energy)
            if low['order']!='24' or high['order']!='40':
                raise ArithmeticError('Check integration orders')
            for r in (low,high):
                if r['channel']!='e'+label or not all(math.isfinite(float(r[k])) for k in header[1:]):
                    raise ArithmeticError('Invalid rate data')
                if abs(float(r['virtual_pole'])+float(r['real_pole']))+abs(float(r['double_pole']))>1.e-11*float(r['born']):
                    raise ArithmeticError('Uncanceled soft singularity')
            drift=max(abs(float(low[k])-float(high[k])) for k in ('virtual','real','inclusive'))
            print(label,energy,'max order change in pb',drift)
            if drift>5.e-9*float(high['born']):
                raise ArithmeticError('Increase integration order')
        combined+=rows
    with open('rates.csv','w') as stream:
        writer=csv.DictWriter(stream,header,lineterminator='\n')
        writer.writeheader()
        writer.writerows(combined)

if __name__=='__main__':
    np.set_printoptions(precision=16)
    for label in 'tbm':
        with open('rates-'+label+'.csv','w') as stream:
            writer=csv.writer(stream,lineterminator='\n')
            writer.writerow('channel energy min_mass mu order born double_pole virtual_pole real_pole virtual soft remainder real inclusive'.split())
            for n,mode in ((24,4),(40,5)):
                for row in process(label,n,mode):
                    print('RESULT',*row,flush=True)
                    writer.writerow(row)
                    stream.flush()

    collect()
