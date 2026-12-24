#!/usr/bin/env python3
"""Direct MadLoop tests of elastic scattering with a neutrino beam."""
import argparse
import csv
from itertools import product
from pathlib import Path
import math
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
CHECKS=HERE.parents[2]/'checks'
sys.path.insert(0,str(CHECKS/'neutral-pair-madloop'))
import portal
from portal import physical,decays,shifts,GRID,generate_log,MASS

def projects():
    for kind,order in [('lepton','QED'),('up','QED'),('down','QED'),('up','QCD'),('down','QCD')]:
        for anti,anti_nu in product([True,False],[False,True]):
            nu='ve~' if anti_nu else 've'
            other=('mu+' if anti else 'mu-') if kind=='lepton' else ('t' if kind=='up' else 'b')+('~' if anti else '')
            yield (kind,order,anti,anti_nu,nu+' '+other+' > '+nu+' '+other)

TASKS=list(projects())
for anti,anti_nu in product([True,False],[False,True]):
    legs=('ve~' if anti_nu else 've')+' '+('e+' if anti else 'e-')
    TASKS.append(('partner','QED',anti,anti_nu,legs+' > '+legs))

def generate(index):
    kind,order,anti,anti_nu,legs=TASKS[index]
    name='transfer'+str(index)
    physical.pair.generate(name,['import model FullDecays-full',
                                 f'generate {legs} QED=2 QCD=0 [virt={order}]'])
    print(index,legs,order,flush=True)


def compile_probe(index):
    kind,order,_,_,process=TASKS[index]
    name='transfer'+str(index)
    if kind=='partner':
        expected=r'3 Born, 263\(\+2\) loops, 58 R2, 0 UV'
    else:
        loops,rational=portal.COUNTS[kind] if order=='QED' else (1,1)
        expected=rf'1 Born, {loops}(?:\(\+2\))? loops, {rational} R2, 0 UV'
    if not re.search('Contributing diagrams generated: '+expected, Path(name+'.log').read_text()):
        raise ValueError('Unexpected loop counts in '+name)
    folder,=Path(name,'SubProcesses').glob('P*_*')
    source=(folder/'loop_matrix.f').read_text()
    denom=4 if kind in ('lepton','partner') else 12
    if (f'Process: {process} ' not in source or not re.search(rf'DATA IDEN/\s*{denom}/',source)
            or not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix=re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module=Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link=folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver=(CHECKS/'pair-gluon-madloop/pairs.f').read_text()
    for old,new in [('@PREFIX@',prefix),('A=PMASS(1)','A=PMASS(2)'),('B=PMASS(3)','B=PMASS(4)'),
                    ('E.LE.MAX(A,B)','2*E.LE.MAX(A,B)'),
                    ('K=SQRT(E*E-A*A)','K=E-A*A/(4*E)'),('Q=SQRT(E*E-B*B)','Q=K'),
                    ('P(:,1)=(/DBLE(E)','P(:,1)=(/DBLE(K)'),('P(:,2)=(/DBLE(E)','P(:,2)=(/DBLE(2*E-K)'),
                    ('P(:,3)=(/DBLE(E)','P(:,3)=(/DBLE(K)'),('P(:,4)=(/DBLE(E)','P(:,4)=(/DBLE(2*E-K)')]:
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


def scan(index,folder,nu,f,scale,phase):
    kind,order,anti,anti_nu,_=TASKS[index]
    name='transfer'+str(index)
    cfg=(portal.parameters('up',nu,'t',scale) if kind=='partner'
         else portal.parameters(kind,nu,f,scale))
    raw=Path(f'{name}-{nu}-{f}-{scale}-{int(phase)}.raw')
    if folder:
        generate_log(name,folder,cfg,4,phase,'shell',raw)
    text=raw.read_text()
    for k,v in [('MLReductionLib',1),('CTModeRun',4),('ImprovePSPoint',1),
                ('HelicityFilterLevel',0),('UseLoopFilter','F'),('UseQPIntegrandForCutTools','T')]:
        if not re.search(r'(?m)^ +> '+k+r'\s*=\s*'+str(v)+r'\s*$',text):
            raise ValueError('Unexpected '+k+' in '+str(raw))
    if 'is unstable' in text:
        raise ValueError('Unstable reduction in '+str(raw))
    record,=[r for r in text.splitlines() if r.startswith('INPUT')]
    actual=list(map(float,record.split()[1:]))
    m=physical.inputs()[MASS[f]]
    expected=[0.,m,0.,m,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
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
        rows[key]=(born,pole,value,double)
    if set(tables)!=set(GRID):
        raise ValueError('Missing grid point')
    hnu=1 if anti_nu else -1
    for rows in tables.values():
        if set(rows)!=set(product((-1,1),repeat=4))|{()} or rows[()][0]<=0:
            raise ValueError('Missing spin projections')
        for fixed,avg in zip(zip(*(v for k,v in rows.items() if k)),rows[()]):
            if abs(math.fsum(fixed)/4-avg)>1.e-10*rows[()][0]:
                raise ValueError('Inconsistent spin sum '+str((fixed,avg)))
        for h in list(rows):
            if h and (h[0]!=hnu or h[2]!=hnu):
                if max(map(abs,rows.pop(h)))>1.e-25*rows[()][0]:
                    raise ValueError('Nonzero sterile state in '+str(raw))
        rows[()]=tuple(2*a for a in rows[()])
    return tables


def chiral(energy,cosine,m,h2,h4,anti,anti_nu):
    """Contractions of unit left and right currents after the Weyl identity."""
    c,d=math.sqrt((1+cosine)/2),math.sqrt((1-cosine)/2)
    def state(h,c,d):
        x,y=(c,d) if h>0 else (-d,c)
        big=math.sqrt(energy)
        left,right=(m/big,big) if (h>0)!=anti else (big,m/big)
        return ((x,y) if anti else (-y,x)),left,right
    ni,no=(0.,1.),(-d,c)
    (fi,li,ri),(fo,lo,ro)=state(h2,1.,0.),state(h4,c,d)
    if anti_nu:
        ni,no=no,ni
    if anti:
        fi,fo=fo,fi
    def dot(a,b):
        return a[0]*b[0]+a[1]*b[1]
    def det(a,b):
        return a[0]*b[1]-a[1]*b[0]
    return det(no,fo)*det(ni,fi)*li*lo,dot(no,fi)*dot(fo,ni)*ri*ro


def charged_variations(nu,f,transfer):
    # The massive-UFO subtractions of the two charged Born components
    # differ, including the tadpole convention in the scalar term.
    sys.path.insert(0,str(CHECKS/'exchange-pair-madloop'))
    import exchange
    w=shifts.weak
    dg,dW=exchange.charged_parameters()
    dm,L,R=shifts.field_shifts(f,'EW')
    vector=2*dg+portal.neutrino_field(nu)+L+dW/(transfer-w.w)
    scalar=vector+2*dm+R-L-dW/w.w-exchange.hhhh.constants()[1]/(transfer-w.w)
    return vector,scalar


def combine(index,folder,nu,f,scale):
    kind,order,anti,anti_nu,_=TASKS[index]
    weak=shifts.weak
    sector='EW' if order=='QED' else 'QCD'
    _,L,R=shifts.field_shifts(f,sector)
    m,partner,charge,iso=weak.fermions[f]
    pref,ds2,dZ=portal.universal()
    A,B=iso-charge*weak.sw**2,-charge*weak.sw**2
    delta=portal.cut(m,partner)[2]
    probes=[scan(index,folder,nu,f,scale,phase) for phase in (False,True)]
    tables={}
    for point in GRID:
        energy,cosine=point
        k=(energy**2-m**2)/(2*energy)
        t=-2*k*k*(1-cosine)
        chi=math.acosh(1-t/(2*m*m))
        soft=4*float(weak.C*shifts.strength(f,sector))*(chi/math.tanh(chi)-1)
        re,im=(data[point] for data in probes)
        out=tables[point]={}
        for spin in sorted(re):
            if not spin:
                continue
            born,P,V,D=re[spin]
            BI,PI,VI,DI=im[spin]
            if born!=BI or D or DI:
                raise ValueError('Check Born projection and double pole')
            x,y=chiral(energy,cosine,float(m),spin[1],spin[3],anti,anti_nu)
            denom=x*A+y*B
            neutral=denom/((1-weak.sw**2)*(t-weak.z))
            total=neutral
            if kind=='partner':
                q2=energy**2 if anti!=anti_nu else 2*m*m-energy**2-t
                v,s=charged_variations(nu,f,q2)
                # Fierz on the two left currents gives the same x
                # as neutral exchange. Two scalar ends leave y.
                vector=x/(q2-weak.w)
                scalar=m*m*y/(2*weak.w*(q2-weak.w))
                total+=vector+scalar
            pred=float(4*k*weak.e**2/(2*weak.sw**2)*total)**2
            if abs(pred-born)>2.e-11*re[()][0]:
                raise ValueError('Chirality or crossing mismatch '+str((index,nu,f,spin,pred,born)))
            if sector=='EW':
                shift=pref+portal.neutrino_field(nu)+dZ/(t-weak.z)
                shift+=(x*(A*L-charge*ds2)+y*(B*R-charge*ds2))/denom
                phase=float(delta*x*A/denom)
                if kind=='partner':
                    shift=(neutral*shift+vector*v+scalar*s)/total
            else:
                shift,phase=L,0.
            p,v=shifts.as_floats(shift,scale)
            values=born,P+2*born*p,PI,V+2*born*v,VI+2*born*phase
            err=abs(complex(values[1],PI)-born*soft)/re[()][0]
            if err>1.e-10 or not all(map(math.isfinite,values)):
                raise ValueError('Pole mismatch '+str((nu,f,scale,point,spin,err)))
            out[spin]=values
        out[()]=tuple(.5*math.fsum(column) for column in zip(*out.values()))
    return tables


def run(index,args):
    kind,order,anti,anti_nu,_=TASKS[index]
    folder=None if args.replay else (next(Path('transfer'+str(index),'SubProcesses').glob('P*_*'))
                                      if args.reuse else compile_probe(index))
    with Path(f'transfer{index}.csv').open('w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow('beam field energy cosine mu h1 h2 h3 h4 born ir_re ir_im re im'.split())
        processes=(('n'+f,f) for f in 'eml') if kind=='partner' else portal.channels(kind)
        for nu,f in processes:
            previous={}
            for scale in (1,2):
                results=combine(index,folder,nu,f,scale)
                for point,spins in results.items():
                    for h,values in spins.items():
                        if scale==2:
                            old=previous[point,h]
                            for pole,finite in ((1,3),(2,4)):
                                if abs(values[finite]-old[finite]-math.log(4)*old[pole])>3.e-9*spins[()][0]:
                                    raise ValueError('Scale mismatch '+str((nu,f,point,h)))
                        previous[point,h]=values
                        writer.writerow([nu.capitalize() if anti_nu else nu,f.upper() if anti else f,
                                         *point,physical.inputs()['MZ']*scale,*(h or ('',)*4),*values])
            print(index,nu,f,flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mg',type=Path)
    p.add_argument('ufo',type=Path)
    p.add_argument('--index',type=int,choices=range(len(TASKS)),action='append')
    p.add_argument('--partners',action='store_true')
    p.add_argument('--generate-only',action='store_true')
    p.add_argument('--generated',action='store_true')
    p.add_argument('--reuse',action='store_true')
    p.add_argument('--replay',action='store_true')
    args=p.parse_args()
    indices=args.index or (range(20,24) if args.partners else range(20))
    if not (args.generated or args.reuse or args.replay):
        decays.prepare(args.mg.resolve(),args.ufo.resolve())
        for i in indices:
            generate(i)
    if not args.generate_only:
        for i in indices:
            run(i,args)

if __name__=='__main__':
    main()
