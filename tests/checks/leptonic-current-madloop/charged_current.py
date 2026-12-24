#!/usr/bin/env python3
"""MadLoop electroweak virtual correction to charged-current lepton scattering."""
import argparse
from contextlib import ExitStack
import csv
from functools import lru_cache
from itertools import permutations, product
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

NAME = 'current'


def reaction(name):
    return 've~ e- > vm~ mu-' if name=='conjugate' else 've e+ > vm mu+'


def generate(mg,ufo,name=NAME):
    decays.prepare(mg.resolve(),ufo.resolve())
    physical.pair.generate(name,['import model FullDecays-full',
        'generate '+reaction(name)+' QED=2 QCD=0 [virt=QED]'])


def compile_probe(name):
    counts = '2 Born, 150 loops, 30 R2, 0 UV'
    if 'Contributing diagrams generated: '+counts not in Path(name+'.log').read_text():
        raise ValueError('Unexpected MadLoop content in '+name)
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if ('Process: '+reaction(name)+' ' not in source
            or not re.search(r'DATA IDEN/\s*4/',source)
            or not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE/'current.f').read_text().replace('@PREFIX@',prefix)
    signs = '(-1.000000000000000D+00)*AMP(1)+(-1.000000000000000D\n     $ +00)*AMP(2)'
    born = (folder/'born_matrix.f').read_text()
    if ('JAMP(1,1) = '+signs+'\n' not in born
            or not re.search(r'CALL FFV.*AMP\(1\)',born)
            or not re.search(r'CALL FFS.*AMP\(2\)',born)):
        raise ValueError('Unexpected Born decomposition')
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    decays.neutral.vacuum.phase_probe(name,folder)
    decays.link_shell(name,folder)
    return folder


def scan(name,folder,beam,field,scale,phase,variant):
    cfg = portal.parameters('lepton',beam,field,scale)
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
    src,target = [physical.inputs()[MASS[x]] for x in (beam,field)]
    expected = [0.,src,0.,target,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    if actual[:-1]!=expected or abs(actual[-1]-GS)>1.e-14:
        raise ValueError('Wrong masses or scale in '+str(raw))
    tables,parts = {},{}
    for line in lines:
        if line.startswith('TREE'):
            vals = list(map(float,line.split()[1:]))
            terms = [complex(a,b) for a,b in zip(vals[::2],vals[1::2])]
            terms = [-x for x in terms]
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
            sign = 1 if name=='conjugate' else -1
            if h and (h[0]!=sign or h[2]!=sign):
                if max(map(abs,rows.pop(h)))>1.e-25*rows[()][0]:
                    raise ValueError('Nonzero sterile state in '+str(raw))
        rows[()] = tuple(2*a for a in rows[()])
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


@lru_cache(None)
def variations(beam,field,energy):
    """Charged vector and unphysical scalar exchange, fixed external spinors."""
    w = shifts.weak
    dg,dW = charged_parameters()
    vector = 2*dg+dW/(energy**2-w.w)
    scalar = vector-dW/w.w-hhhh.constants()[1]/(energy**2-w.w)
    for lepton in (beam,field):
        nu = portal.neutrino_field('n'+lepton)
        dm,L,R = shifts.field_shifts(lepton,'EW')
        vector += (nu+L)/2
        scalar += dm+(nu+R)/2
    return vector,scalar


def soft(beam,field,energy,cosine):
    """Single spacelike cusp, in units of the squared Born amplitude."""
    w = shifts.weak
    a,b = [w.fermions[f][0] for f in (beam,field)]
    s = w.mp.mpf(energy)**2
    dot = ((s+a*a)*(s+b*b)-cosine*(s-a*a)*(s-b*b))/(4*s)
    chi = w.mp.acosh(dot/(a*b))
    return float(4*w.C*w.e**2*(chi/w.mp.tanh(chi)-1))

def combine(name,folder,beam,field,scale,variant):
    real,imag = [scan(name,folder,beam,field,scale,phase,variant) for phase in (False,True)]
    tables = {}
    for point in GRID:
        re,im = real[0][point],imag[0][point]
        prediction = soft(beam,field,*point)
        out = tables[point] = {}
        for spin in sorted(re):
            if not spin:
                continue
            B,P,V,D = re[spin]
            BI,PI,VI,DI = im[spin]
            terms = real[1][point,spin]
            shifts_by_term = variations(beam,field,point[0])
            if (B!=BI or D or DI or terms!=imag[1][point,spin]
                    or len(terms)!=len(shifts_by_term)):
                raise ValueError('Check Born projection and double pole')
            # Each variation multiplies a signed Born component.  Interfere
            # the result with the entire tree, including both exchanges.
            ct = []
            for partial,t in zip(terms,shifts_by_term):
                weight = sum(terms).conjugate()*partial
                if abs(weight.imag)>1.e-12*re[()][0]:
                    raise ValueError('Expected real Born weights')
                ct.extend(2*weight.real*x for x in shifts.as_floats(t,scale))
            values = B,P+fsum(ct[::2]),PI,V+fsum(ct[1::2]),VI,P,V,VI,*ct
            err = abs(complex(values[1],PI)-B*prediction)/re[()][0]
            if (err>1.e-11 and variant=='shell') or not all(map(isfinite,values)):
                raise ValueError('Pole mismatch '+str((beam,field,scale,point,spin,err)))
            out[spin] = values
        out[()] = tuple(fsum(column)/2 for column in zip(*out.values()))
    return tables


def run(args):
    name = 'conjugate' if args.conjugate else NAME
    if not (args.reuse or args.replay):
        generate(args.mg,args.ufo,name)
    fixed = 'h1 h2 h3 h4 '
    key = 'beam field energy cosine mu '
    result = 'born ir_re ir_im re im'
    files = ['averaged','helicity','native-averaged','native-helicity','subtractions']
    with ExitStack() as stack:
        writers = {}
        for stem in files:
            out = csv.writer(stack.enter_context(open(stem+'.csv','w')),lineterminator='\n')
            header = key+(fixed if 'averaged' not in stem else '')
            if stem=='subtractions':
                header += 'bare_pole bare_re bare_im w_pole w_re scalar_pole scalar_re'
            else:
                header += result
            out.writerow(header.split())
            writers[stem] = out
        worst = {k:0. for k in ('scale','native')}
        diagnostic = csv.writer(stack.enter_context(open('pole-checks.csv','w')),lineterminator='\n')
        diagnostic.writerow((key+'shell_error native_error native_status').split())
        physical_count = native_failures = 0
        if args.replay:
            folder = None
        elif args.reuse:
            folder, = Path(name,'SubProcesses').glob('P*_*')
        else:
            folder = compile_probe(name)
        for beam,field in permutations('eml',2):
            labels = [beam.upper(), field.upper()] if args.conjugate else [beam, field]
            base = {}
            for scale in (1,2):
                mu = physical.inputs()['MU_R']*scale
                shell = combine(name,folder,beam,field,scale,'shell')
                native = combine(name,folder,beam,field,scale,'native')
                for point,table in shell.items():
                    norm = table[()][0]
                    prediction = soft(beam,field,*point)
                    def residual(rows):
                        return max(abs(complex(p,q)-prediction*b) for b,p,q,*_ in rows.values())/norm
                    primary,unmatched = residual(table),residual(native[point])
                    if primary>1.e-11:
                        raise ArithmeticError('Unexpected massive pole')
                    failed = unmatched>1.e-11
                    native_failures += failed
                    diagnostic.writerow([*labels,*point,mu,primary,unmatched,'FAIL' if failed else 'PASS'])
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
                        head = [*labels,*point,mu,*h]
                        writers[stem].writerow(head+list(values))
                        writers['native-'+stem].writerow(head+list(raw))
                        if h:
                            physical_count += 1
                            writers['subtractions'].writerow(head+list(row[5:]))
            print(beam,field,worst,flush=True)
        print('Native scalar-input soft-pole failures',native_failures,'of',physical_count//4)
        if physical_count!=96 or worst['scale']>1.e-10:
            raise ValueError('Incomplete coverage or inconsistent scale dependence')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    parser.add_argument('--conjugate', action='store_true',help='Generate antineutrino and lepton currents')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='reuse compiled probes')
    group.add_argument('--replay',action='store_true',help='recover from saved logs')
    run(parser.parse_args())
