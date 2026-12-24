#!/usr/bin/env python3
"""Independent direct MadLoop projections for two massive fermion lines."""
import argparse
import csv
from itertools import product
import math
from pathlib import Path
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
CHECKS=HERE.parents[2]/'checks'
sys.path.insert(0,str(CHECKS/'charged-pair-full-madloop'))
import currents
from currents import portal,shifts,physical,decays,weak,mp,GRID,generate_log


def projects():
    for kind,order in [('lepton','QED'),('up','QED'),('down','QED'),('up','QCD'),('down','QCD')]:
        for anti_a,anti_b in product([False,True],[True,False]):
            first='e+' if anti_a else 'e-'
            second=('mu+' if anti_b else 'mu-') if kind=='lepton' else (
                't' if kind=='up' else 'b')+('~' if anti_b else '')
            labels=first+' '+second
            yield kind,order,anti_a,anti_b,labels+' > '+labels


TASKS=list(projects())
for sign in (False,True):
    pair="e+ e+" if sign else "e- e-"
    TASKS.append(('identical','QED',sign,sign,pair+' > '+pair))


def generate(index):
    kind,order,anti_a,anti_b,legs=TASKS[index]
    name='charged'+str(index)
    physical.pair.generate(name,['import model FullDecays-full',
                                  f'generate {legs} QED=2 QCD=0 [virt={order}]'])
    print(index,legs,order,flush=True)


def compile_probe(index):
    kind,order,_,_,process=TASKS[index]
    name='charged'+str(index)
    if kind=='identical':
        expected=r'8 Born, 770\(\+6\) loops, 158 R2, 0 UV'
    elif order=='QED':
        loops,rational=currents.COUNTS[kind]
        expected=rf'4 Born, {loops}\(\+3\) loops, {rational} R2, 0 UV'
    else:
        expected=r'4 Born, 4 loops, 4 R2, 0 UV'
    if not re.search('Contributing diagrams generated: '+expected, Path(name+'.log').read_text()):
        raise ValueError('Unexpected loop counts in '+name)
    folder,=Path(name,'SubProcesses').glob('P*_*')
    source=(folder/'loop_matrix.f').read_text()
    denom=8 if kind=='identical' else 4 if kind=='lepton' else 12
    if (f'Process: {process} ' not in source or not re.search(rf'DATA IDEN/\s*{denom}/',source)
            or not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix=re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module=Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link=folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver=(CHECKS/'pair-gluon-madloop/pairs.f').read_text()
    for old,new in [('@PREFIX@',prefix),('PMASS(3)','PMASS(2)'),
                    ('REAL*16 E,','REAL*16 E1,E2,E,'),
                    ('E.LE.MAX(A,B)','2*E.LE.A+B'),
                    ('K=SQRT(E*E-A*A)','E1=E+(A*A-B*B)/(4*E)\n        E2=2*E-E1\n        K=SQRT((E1-A)*(E1+A))'),
                    ('Q=SQRT(E*E-B*B)','Q=K'),
                    ('P(:,1)=(/DBLE(E)','P(:,1)=(/DBLE(E1)'),('P(:,2)=(/DBLE(E)','P(:,2)=(/DBLE(E2)'),
                    ('P(:,3)=(/DBLE(E)','P(:,3)=(/DBLE(E1)'),('P(:,4)=(/DBLE(E)','P(:,4)=(/DBLE(E2)')]:
        if old not in driver:
            raise ValueError('Probe source changed: '+old)
        driver=driver.replace(old,new)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,stderr=subprocess.STDOUT)
    decays.neutral.vacuum.phase_probe(name,folder)
    decays.link_shell(name,folder)
    return folder


def scan(index,folder,b,f,scale,phase):
    kind,order,anti_a,anti_b,_=TASKS[index]
    name='charged'+str(index)
    cfg=(portal.parameters('up',b,'t',scale) if kind=='identical'
         else portal.parameters(kind,b,f,scale))
    raw=Path(f'{name}-{b}-{f}-{scale}-{int(phase)}.raw')
    if folder:
        generate_log(name,folder,cfg,4,phase,'shell',raw)
    primary=read(raw,4,kind,cfg,b,f)
    text=raw.read_text()
    if 'is unstable' in text:
        # Retry the other independent quadruple-precision reduction.
        # Keep both raw projections for diagnosis and replay.
        mode=5
        raw=raw.with_suffix('.mode5.raw')
        if folder:
            generate_log(name,folder,cfg,mode,phase,'shell',raw)
        rescue=read(raw,mode,kind,cfg,b,f)
        # MadLoop retains all terms under a W03 warning. Require both
        # quadruple reductions, both complete helicity sums and a tighter
        # agreement than the downstream independent signed check.
        delta=max(abs(x-y)/rows[()][0] for point,rows in primary.items()
                  for h,row in rows.items() for x,y in zip(row,rescue[point][h]))
        print(raw,'W03 recheck modes 4 and 5, maximum scaled residual',delta,flush=True)
        if delta>1.e-12:
            raise ValueError('Inconsistent quadruple reductions in '+str(raw))
    return primary


def read(raw,mode,kind,cfg,b,f):
    text=raw.read_text()
    for k,v in [('MLReductionLib',1),('CTModeRun',mode),('ImprovePSPoint',1),
                ('HelicityFilterLevel',0),('UseLoopFilter','F'),('UseQPIntegrandForCutTools','T')]:
        if not re.search(r'(?m)^ +> '+k+r'\s*=\s*'+str(v)+r'\s*$',text):
            raise ValueError('Unexpected '+k+' in '+str(raw))
    if any('is unstable' in line and '##W03 WARNING Contribution' not in line
           for line in text.splitlines()):
        raise ValueError('Unstable reduction in '+str(raw))
    record,=[r for r in text.splitlines() if r.startswith('INPUT')]
    actual=list(map(float,record.split()[1:]))
    n,m=(physical.inputs()[portal.MASS[x]] for x in (b,f))
    expected=[n,m,n,m,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    if actual[:-1]!=expected or abs(actual[-1]-portal.GS)>1.e-14:
        raise ValueError('Wrong masses or scale in '+str(raw))
    tables={}
    for line in text.splitlines():
        if not line.startswith(('ALL ','FIXED ')):
            continue
        marker,*values,status=line.split()
        if status!='120' or not all(map(math.isfinite,map(float,values))):
            raise ValueError('Failed reduction in '+str(raw))
        if marker=='ALL':
            point=tuple(map(float,values[:2]))
            if point in tables:
                raise ValueError('Repeated point')
            rows=tables[point]={}
            key=()
        else:
            key=tuple(map(int,values[:4]))
        if key in rows:
            raise ValueError('Repeated spin')
        born,value,pole,double=map(float,values[-4:])
        # MadLoop's generated denominator includes the pair symmetry.
        # Strip it here so the physical integral can supply it once.
        symmetry=2 if kind=='identical' else 1
        rows[key]=tuple(symmetry*v for v in (born,pole,value,double))
    if set(tables)!=set(GRID):
        raise ValueError('Missing grid point')
    for rows in tables.values():
        if set(rows)!=set(product((-1,1),repeat=4))|{()} or rows[()][0]<=0:
            raise ValueError('Missing spin projections')
        for fixed,avg in zip(zip(*(v for k,v in rows.items() if k)),rows[()]):
            if abs(math.fsum(fixed)/4-avg)>1.e-10*rows[()][0]:
                raise ValueError('Inconsistent spin sum '+str((fixed,avg)))
    return tables


def line(label,mass,energy,k,h,j,z,second):
    """Chiral Weyl currents. Store only the coefficient of i for y."""
    def state(h,z):
        high=mp.sqrt(energy+k)
        low=mass/high
        c,d=mp.sqrt((1+z)/2),mp.sqrt((1-z)/2)
        x,y=(c,d) if h>0 else (-d,c)
        if second!=label.isupper():
            x,y=-y,x
        if label.isupper():
            L,R=(high,-low) if h>0 else (low,-high)
        else:
            L,R=(low,high) if h>0 else (high,low)
        return x,y,L,R
    start,end=state(h,1),state(j,z)
    (x,y,l,r),(u,v,a,b)=(start,end) if label.isupper() else (end,start)
    axis=(x*u+y*v,x*v+y*u,y*u-x*v,x*u-y*v)
    J=(tuple(t*l*a for t in axis),
       tuple(t*r*b*(1 if j==0 else -1) for j,t in enumerate(axis)))
    return J,(l*b+r*a)*axis[0],(l*b-r*a)*axis[0]


def term(beam,field,energy,cosine,spin,order):
    """Differentiate the chiral exchange at fixed physical spinors."""
    dE,ds2,dZ,dH,dT,dv,prefactor=currents.constants()
    a,b=beam.lower(),field.lower()
    mi,_,Qi,ti=weak.fermions[a]
    mf,n,Qf,tf=weak.fermions[b]
    Ai,Bi=ti-Qi*weak.sw**2,-Qi*weak.sw**2
    Af,Bf=tf-Qf*weak.sw**2,-Qf*weak.sw**2
    di,Li,Ri=shifts.field_shifts(a,'EW')
    df,Lf,Rf=shifts.field_shifts(b,'EW')
    Ei=energy/2+(mi**2-mf**2)/(2*energy)
    k=mp.sqrt(Ei**2-mi**2)
    t=-2*k*k*(1-cosine)
    xi,hi,pi=line(beam,mi,Ei,k,spin[0],spin[2],cosine,False)
    xf,hf,pf=line(field,mf,energy-Ei,k,spin[1],spin[3],cosine,True)
    born=left=0
    change=shifts.Terms()
    incoming=zip(xi,(Ai,Bi),(Li,Ri))
    outgoing=zip(xf,(Af,Bf),(Lf,Rf),(True,False))
    for (x,g,l),(y,h,r,is_left) in product(incoming,outgoing):
        J=x[0]*y[0]-x[1]*y[1]+x[2]*y[2]-x[3]*y[3]
        photon=J*Qi*Qf*weak.e**2/t
        neutral=J*g*h*(weak.e/(weak.sw*weak.cw))**2/(t-weak.z)
        born+=photon+neutral
        if is_left:
            left+=photon+neutral
        change+=photon*(2*dE+l+r)
        change+=neutral*(prefactor+l+r+dZ/(t-weak.z)-(Qi/g+Qf/h)*ds2)
    chi=mi*mf*pi*pf*ti*tf/weak.z*(weak.e/(weak.sw*weak.cw))**2/(t-weak.z)
    higgs=-hi*hf*mi*mf/weak.vev**2/(t-weak.h)
    born+=chi+higgs
    if order=='QCD':
        dm,L,_=shifts.field_shifts(b,'QCD')
        change=born*L+(chi+higgs)*dm
        phase=0.
    else:
        common=di+df-2*dv+(Li+Ri+Lf+Rf)/2
        change+=chi*(common+(dZ-dT)/(t-weak.z))
        change+=higgs*(common+dH/(t-weak.h))
        left+=(chi+higgs)/2
        phase=left*currents.cut(mf,n)[2]
        if chi and mf>n+weak.mw:
            dm,l,r=weak.external(b,'U')
            phase+=chi*mp.im(dm.finite/mf+(Af/(Af-Bf)-mp.mpf('.5'))*(r.finite-l.finite))
    return born,change,phase


def variation(beam,field,energy,cosine,spin,order):
    born,change,phase=term(beam,field,energy,cosine,spin,order)
    if beam==field:
        # Exchange the two outgoing spin states. The rotation by pi
        # bringing the swapped leg into the positive-x half plane adds
        # a phase -h1*h2*h3*h4 in our real external basis.
        h1,h2,h3,h4=spin
        b,c,p=term(beam,field,energy,-cosine,(h1,h2,h4,h3),order)
        parity=h1*h2*h3*h4
        born+=parity*b
        change+=parity*c
        phase+=parity*p
    return float(born**2),change*(2*born),float(phase*2*born)


def infrared(beam,field,energy,z,order):
    m,_,Qi,_=weak.fermions[beam.lower()]
    n,_,Qf,_=weak.fermions[field.lower()]
    s=energy**2
    Ei=(s+m*m-n*n)/(2*energy)
    k2=Ei*Ei-m*m
    def eik(c,weight=False):
        x=mp.acosh(c)
        return (x-(1j*mp.pi if weight else 0))/mp.tanh(x)-1
    if order=='QCD':
        return complex(4*weak.C*shifts.strength(field.lower(),'QCD')*eik(1+k2*(1-z)/n**2))
    total=sum(q*q*eik(1+k2*(1-z)/M**2) for M,q in ((m,Qi),(n,Qf)))
    product=(s-m*m-n*n)/2
    factor=1 if beam.isupper()==field.isupper() else -1
    total+=2*factor*Qi*Qf*(eik((product-k2*(1-z))/(m*n))-eik(product/(m*n),True))
    return complex(4*weak.C*weak.e**2*total)


def combine(index,folder,beam,field,scale):
    kind,order,anti_a,anti_b,_=TASKS[index]
    probes=[scan(index,folder,beam,field,scale,phase) for phase in (False,True)]
    beam=beam.upper() if anti_a else beam
    field=field.upper() if anti_b else field
    tables={}
    for point in GRID:
        re,im=(data[point] for data in probes)
        expected=infrared(beam,field,*point,order)
        out=tables[point]={}
        for spin in sorted(re):
            if not spin:
                continue
            born,P,V,D=re[spin]
            BI,PI,VI,DI=im[spin]
            if born!=BI or D or DI:
                raise ValueError('Wrong phase control')
            predicted,ct,phase=variation(beam,field,*point,spin,order)
            if abs(predicted-born)>1.e-10*re[()][0]:
                raise ValueError('Born mismatch '+str((beam,field,point,spin,predicted,born)))
            p,v=shifts.as_floats(ct,scale)
            values=born,P+p,PI,V+v,VI+phase
            err=abs(complex(P+p,PI)-expected*born)/re[()][0]
            if err>1.e-10 or not all(map(math.isfinite,values)):
                raise ValueError('Pole mismatch '+str((beam,field,point,spin,err,expected,(P+p+1j*PI)/born)))
            out[spin]=values
        out[()]=tuple(math.fsum(x)/4 for x in zip(*out.values()))
    return tables


def run(index,args):
    kind,order,anti_a,anti_b,_=TASKS[index]
    folder=None if args.replay else (next(Path('charged'+str(index),'SubProcesses').glob('P*_*'))
                                     if args.reuse else compile_probe(index))
    with Path(f'charged{index}.csv').open('w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow('beam field energy cosine mu h1 h2 h3 h4 born ir_re ir_im re im'.split())
        probes=((f,f) for f in 'eml') if kind=='identical' else currents.channels(kind)
        for nu,f in probes:
            previous={}
            for scale in (1,2):
                results=combine(index,folder,nu,f,scale)
                for point,spins in results.items():
                    for h,values in spins.items():
                        if scale==2:
                            old=previous[point,h]
                            for pole,finite in ((1,3),(2,4)):
                                if abs(values[finite]-old[finite]-math.log(4)*old[pole])>1.e-8*spins[()][0]:
                                    raise ValueError('Scale mismatch '+str((nu,f,point,h)))
                        previous[point,h]=values
                        writer.writerow([nu.upper() if anti_a else nu,f.upper() if anti_b else f,
                                         *point,physical.inputs()['MZ']*scale,*(h or ('',)*4),*values])
            print(index,nu,f,flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mg',type=Path)
    p.add_argument('ufo',type=Path)
    p.add_argument('--index',type=int,choices=range(len(TASKS)),action='append')
    p.add_argument('--identical',action='store_true')
    p.add_argument('--generate-only',action='store_true')
    p.add_argument('--generated',action='store_true')
    p.add_argument('--reuse',action='store_true')
    p.add_argument('--replay',action='store_true')
    args=p.parse_args()
    indices=args.index or (range(20,22) if args.identical else range(20))
    if not (args.generated or args.reuse or args.replay):
        decays.prepare(args.mg.resolve(),args.ufo.resolve())
        for i in indices:
            generate(i)
    if not args.generate_only:
        for i in indices:
            run(i,args)


if __name__=='__main__':
    main()
