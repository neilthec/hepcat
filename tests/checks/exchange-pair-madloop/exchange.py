#!/usr/bin/env python3
"""MadLoop electroweak virtual correction to neutrino annihilation with crossed exchange."""
import argparse
from contextlib import ExitStack
import csv
from functools import lru_cache
from itertools import product
from math import fsum, isfinite, log
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'pair-gluon-madloop'))
from pairs import decays, physical, GRID, MASS, GS, generate_log
import decay_shifts as shifts
sys.path.insert(0,str(HERE.parent/'neutral-pair-madloop'))
import portal
sys.path.insert(0,str(HERE.parent/'closed-hhhh-madloop'))
import scalar as hhhh

SLOTS = {'neutrino':'ve ve~','charged':'e- e+'}
COUNTS = {'neutrino':'2 Born, 84(+4) loops, 34 R2, 0 UV',
          'charged':'3 Born, 263(+2) loops, 58 R2, 0 UV'}
BEAMS = portal.BEAMS


def generate(mg,ufo):
    decays.prepare(mg.resolve(),ufo.resolve())
    for name,daughters in SLOTS.items():
        physical.pair.generate(name,['import model FullDecays-full',
            f'generate ve ve~ > {daughters} QED=2 QCD=0 [virt=QED]'])


def compile_probe(name, request=None):
    if request is None:
        process = 've ve~ > '+SLOTS[name]
        counts = COUNTS[name]
    else:
        process, counts = request
    if 'Contributing diagrams generated: '+counts not in Path(name+'.log').read_text():
        raise ValueError('Unexpected MadLoop content in '+name)
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if (f'Process: {process} ' not in source
            or not re.search(r'DATA IDEN/\s*4/',source)
            or not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE.parent/'pair-gluon-madloop/pairs.f').read_text().replace('@PREFIX@',prefix)
    n = int(counts.split()[0])
    signs = '(-1.000000000000000D+00)*AMP(1)'+''.join(f'+AMP({i})' for i in range(2,n+1))
    if 'JAMP(1,1) = '+signs+'\n' not in (folder/'born_matrix.f').read_text():
        raise ValueError('Unexpected Born decomposition')
    driver = driver.replace('      CALL SETPARA',
        f'      COMPLEX*32 PARTS({n})\n      COMMON/{prefix}MP_AMPS/PARTS\n      CALL SETPARA')
    driver = driver.replace('        ENDDO',
        "          WRITE(*,'(A,6ES39.27E3)') 'TREE', PARTS\n        ENDDO")
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    decays.neutral.vacuum.phase_probe(name,folder)
    decays.link_shell(name,folder)
    return folder


def scan(name,folder,beam,field,scale,phase,variant,*,inverse=False):
    cfg = (portal.parameters('lepton',beam,field,scale) if inverse and beam!='n'+field
           else portal.parameters('up',beam,'t',scale))
    raw = Path(f'{beam}-{field}-{scale}-{variant}-{int(phase)}.raw')
    if folder:
        generate_log(name,folder,cfg,4,phase,variant,raw)
    text = raw.read_text()
    for k,v in [('MLReductionLib',1),('CTModeRun',4),('ImprovePSPoint',1),
                ('HelicityFilterLevel',0),('UseLoopFilter','F'),('UseQPIntegrandForCutTools','T')]:
        if not re.search(r'(?m)^ +> '+k+r'\s*=\s*'+str(v)+r'\s*$',text):
            raise ValueError('Unexpected '+k+' in '+str(raw))
    if 'is unstable' in text:
        raise ValueError('Unstable reduction in '+str(raw))
    lines = text.splitlines()
    record, = [r for r in lines if r.startswith('INPUT')]
    actual = list(map(float,record.split()[1:]))
    target = 0. if name=='neutrino' else physical.inputs()[MASS[field]]
    expected = [0.,0.,target,target,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    if inverse:
        expected[:4] = [target,target,0.,0.]
    if actual[:-1]!=expected or abs(actual[-1]-GS)>1.e-14:
        raise ValueError('Wrong masses or scale in '+str(raw))
    tables,parts = {},{}
    for line in lines:
        if line.startswith('TREE'):
            vals = list(map(float,line.split()[1:]))
            terms = [complex(a,b) for a,b in zip(vals[::2],vals[1::2])]
            terms[0] *= -1
            if abs(abs(sum(terms))**2-rows[key][0])>1.e-10*rows[()][0]:
                raise ValueError('Born components in '+str(raw))
            parts[point,key] = terms
            continue
        if not line.startswith(('ALL ','FIXED ')):
            continue
        marker,*values,status = line.split()
        if status!='120' or not all(map(isfinite,map(float,values))):
            raise ValueError('Failed reduction in '+str(raw))
        if marker=='ALL':
            point = tuple(map(float,values[:2]))
            if point in tables:
                raise ValueError('Repeated point')
            rows = tables[point] = {}
            key = ()
        else:
            key = tuple(map(int,values[:4]))
        if key in rows:
            raise ValueError('Repeated spin')
        born,value,pole,double = map(float,values[-4:])
        rows[key] = (born,pole,value,double)
    if set(tables)!=set(GRID):
        raise ValueError('Missing grid point')
    for rows in tables.values():
        if set(rows)!=set(product((-1,1),repeat=4))|{()} or rows[()][0]<=0:
            raise ValueError('Missing spin projections')
        for fixed,avg in zip(zip(*(v for k,v in rows.items() if k)),rows[()]):
            if abs(fsum(fixed)/4-avg)>1.e-10*rows[()][0]:
                raise ValueError('Inconsistent spin sum')
        for h in list(rows):
            if h and ((h[2:] if inverse else h[:2])!=(-1,1) or (name=='neutrino' and h[2:]!=(-1,1))):
                if max(map(abs,rows.pop(h)))>1.e-25*rows[()][0]:
                    raise ValueError('Nonzero sterile state in '+str(raw))
        if not inverse:
            rows[()] = tuple(4*a for a in rows[()])
    return tables,parts


@lru_cache(None)
def charged_parameters():
    weak = shifts.weak
    c = weak.Bosons(weak.mz,weak.mw,weak.mh,4*weak.mp.pi/weak.e**2).counterterms()
    p = physical.inputs()
    ct = shifts.ct
    e,W,Z,H,_ = ct.parameters(p)
    uv,finite = [ct.constants(p,pole) for pole in (True,False)]
    dE,dW,dZ,dh,tad = [weak.Terms(a,0,b) for a,b in zip(uv,finite)]
    ds = -W/(Z-W)*(dW/W-dZ/Z)/2
    dg = c['dg_over_g']+dE/e-ds
    dW += c['dM2_W']
    return dg,dW


def variations(beam,field,energy,cos,spin):
    w = shifts.weak
    q = energy**2
    neutral = portal.fractional(beam,field,energy,*spin[2:])[0]
    if field in BEAMS:
        t = -q*(1-cos)/2
        _,_,dz = portal.universal()
        return neutral,neutral + dz*(1/(t-w.z)-1/(q-w.z))
    m = w.fermions[field][0]
    t = m*m-q*(1-w.mp.sqrt(1-4*m*m/q)*cos)/2
    dg,dW = charged_parameters()
    dm,L,R = shifts.field_shifts(field,'EW')
    vector = 2*dg+portal.neutrino_field(beam)+L+dW/(t-w.w)
    # With the tadpole set to zero the scalar mass has a -dt/v shift.
    scalar = vector+2*dm+R-L-dW/w.w-hhhh.constants()[1]/(t-w.w)
    return neutral,vector,scalar

def combine(name,folder,beam,field,scale,variant,*,inverse=False):
    real,imag = [scan(name,folder,beam,field,scale,phase,variant,inverse=inverse) for phase in (False,True)]
    tables = {}
    for point in GRID:
        re,im = real[0][point],imag[0][point]
        soft = 0. if name=='neutrino' else shifts.soft_pair(field,'EW',point[0])
        out = tables[point] = {}
        for spin in sorted(re):
            if not spin:
                continue
            B,P,V,D = re[spin]
            BI,PI,VI,DI = im[spin]
            terms = real[1][point,spin]
            if inverse and beam!='n'+field:
                shifts_by_term = [portal.fractional(beam,field,point[0],*spin[:2])[0]]
            else:
                shifts_by_term = variations(beam,field,*point,spin[2:]+spin[:2] if inverse else spin)
            if (B!=BI or D or DI or terms!=imag[1][point,spin]
                    or len(terms)!=len(shifts_by_term)):
                raise ValueError('Check Born projection and double pole')
            # Each variation multiplies a signed Born component.  Interfere
            # the result with the entire tree, including the exchange term.
            ct = []
            for partial,t in zip(terms,shifts_by_term):
                weight = sum(terms).conjugate()*partial
                if abs(weight.imag)>1.e-12*re[()][0]:
                    raise ValueError('Expected real Born weights')
                ct.extend(2*weight.real*x for x in shifts.as_floats(t,scale))
            values = B,P+fsum(ct[::2]),PI,V+fsum(ct[1::2]),VI,P,V,VI,*ct
            err = abs(complex(values[1],PI)-B*soft)/re[()][0]
            if err>1.e-11 or not all(map(isfinite,values)):
                raise ValueError('Pole mismatch '+str((beam,field,scale,point,spin,err)))
            out[spin] = values
        out[()] = tuple(fsum(column)/(4 if inverse else 1) for column in zip(*out.values()))
    return tables


def run(args):
    if not (args.reuse or args.replay):
        generate(args.mg,args.ufo)
    fixed = 'h1 h2 h3 h4 '
    key = 'beam field energy cosine mu '
    result = 'born ir_re ir_im re im'
    files = ['averaged','helicity','native-averaged','native-helicity','subtractions']
    for name in SLOTS:
        with ExitStack() as stack:
            writers = {}
            for label in files:
                filename = label.replace('native-', 'native-'+name+'-') if 'native-' in label else name+'-'+label
                out = csv.writer(stack.enter_context(open(filename+'.csv','w')),lineterminator='\n')
                header = key+(fixed if 'averaged' not in label else '')
                if label=='subtractions':
                    header += 'bare_pole bare_re bare_im s_pole s_re t_pole t_re'
                    if name=='charged':
                        header += ' scalar_pole scalar_re'
                else:
                    header += result
                out.writerow(header.split())
                writers[label] = out
            worst = {k:0. for k in ('scale','native')}
            physical_count = 0
            if args.replay:
                folder = None
            elif args.reuse:
                folder, = Path(name,'SubProcesses').glob('P*_*')
            else:
                folder = compile_probe(name)
            for beam in BEAMS:
                field = beam if name=='neutrino' else beam[-1]
                base = {}
                for scale in (1,2):
                    mu = physical.inputs()['MU_R']*scale
                    shell = combine(name,folder,beam,field,scale,'shell')
                    native = combine(name,folder,beam,field,scale,'native')
                    for point,table in shell.items():
                        norm = table[()][0]
                        for h,row in table.items():
                            values = row[:5]
                            raw = native[point][h][:5]
                            if scale==1:
                                base[point,h] = values
                            else:
                                b,p,q,r,s = base[point,h]
                                expected = (b,p,q,r+p*log(4),s+q*log(4))
                                worst['scale'] = max(worst['scale'],max(
                                    abs(a-b) for a,b in zip(values,expected))/norm)
                            worst['native'] = max(worst['native'],max(
                                abs(a-b) for a,b in zip(values,raw))/norm)
                            stem = 'helicity' if h else 'averaged'
                            head = [beam,field,*point,mu,*h]
                            writers[stem].writerow(head+list(values))
                            writers['native-'+stem].writerow(head+list(raw))
                            if h:
                                physical_count += 1
                                writers['subtractions'].writerow(head+list(row[5:]))
                print(beam,field,worst,flush=True)
        if physical_count!=(12 if name=='neutrino' else 48) or worst['scale']>1.e-10:
            raise ValueError('Incomplete coverage or inconsistent scale dependence')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='reuse compiled probes')
    group.add_argument('--replay',action='store_true',help='recover from saved logs')
    run(parser.parse_args())
