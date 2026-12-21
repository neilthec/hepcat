#!/usr/bin/env python3
"""MadLoop electroweak virtual correction to neutral fermion production."""
import argparse
from contextlib import ExitStack
import csv
from functools import lru_cache
from itertools import combinations, product
from math import fsum, isfinite, log, pi
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'pair-gluon-madloop'))
from pairs import decays, physical, GRID, MASS, GS, generate_log
import decay_shifts as shifts
from residues import cut

SLOTS = {'nu':'vm vm~','lepton':'mu- mu+','up':'t t~','down':'b b~'}
COUNTS = {'nu':(42,17),'lepton':(113,28),'up':(133,30),'down':(133,30)}
BEAMS = ('ne','nm','nl')
YUK = dict(e='yme',m='ymm',l='ymtau',u='ymup',d='ymdo',c='ymc',s='yms',t='ymt',b='ymb')


def populate():
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models/Portal')
    dest.mkdir()
    for path in src.glob('*.py'):
        shutil.copyfile(path,dest/path.name)
    for key,end in [('particles','# Wavefunction renormalization'),
                    ('CT_parameters','# UV vertices'),
                    ('CT_vertices','# UV vertices'),
                    ('CT_couplings','# UV couplings')]:
        path = dest/(key+'.py')
        text = path.read_text()
        path.write_text(text[:text.index(end)])
    for name,daughters in SLOTS.items():
        physical.pair.generate(name,['import model Portal-full',
            f'generate ve ve~ > {daughters} QED=2 QCD=0 [virt=QED]'])
        print('Generated',name,flush=True)


def compile_probe(name):
    loops,rational = COUNTS[name]
    counts = f'1 Born, {loops}(+2) loops, {rational} R2, 0 UV'
    if 'Contributing diagrams generated: '+counts not in Path(name+'.log').read_text():
        raise ValueError('Unexpected MadLoop content in '+name)
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if (f'Process: ve ve~ > {SLOTS[name]} ' not in source
            or not re.search(r'DATA IDEN/\s*4/',source)
            or not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE.parent/'pair-gluon-madloop/pairs.f').read_text().replace('@PREFIX@',prefix)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    decays.neutral.vacuum.phase_probe(name,folder)
    decays.link_shell(name,folder)
    return folder


def channels(name):
    if name=='nu':
        yield from combinations(BEAMS,2)
        return
    for beam,field in product(BEAMS,dict(lepton='eml',up='uct',down='dsb')[name]):
        if beam!='n'+field:
            yield beam,field


def parameters(name,beam,field,scale):
    p = physical.inputs()
    p.update(lamWS=0.,aS=GS**2/(4*pi))
    p['MU_R'] *= scale
    # Permute whole generations, including mass-dependent Yukawa
    # couplings. All closed-loop terms remain present exactly once.
    leptons = [beam[-1]]
    if name in ('nu','lepton'):
        leptons.append(field[-1])
    leptons += [x for x in 'eml' if x not in leptons]
    quarks = ['ud','cs','tb']
    if name in ('up','down'):
        index, = [i for i,pair in enumerate(quarks) if field in pair]
        quarks[index],quarks[2] = quarks[2],quarks[index]
    order = ''.join(leptons+quarks)
    if len(set(order))!=9:
        raise ValueError('Invalid flavor permutation')
    original = dict(p)
    for old,new in zip('emludcstb',order):
        p[MASS[old]] = p[YUK[old]] = original[MASS[new]]
    return p


def scan(name,folder,beam,field,scale,phase,variant):
    cfg = parameters(name,beam,field,scale)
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
    target = 0. if name=='nu' else physical.inputs()[MASS[field]]
    expected = [0.,0.,target,target,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    if actual[:-1]!=expected or abs(actual[-1]-GS)>1.e-14:
        raise ValueError('Wrong masses or scale in '+str(raw))
    tables = {}
    for line in lines:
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
            if h and (h[:2]!=(-1,1) or (name=='nu' and h[2:]!=(-1,1))):
                if max(map(abs,rows.pop(h)))>1.e-25*rows[()][0]:
                    raise ValueError('Nonzero sterile state in '+str(raw))
        rows[()] = tuple(4*a for a in rows[()])
    return tables


@lru_cache(None)
def universal():
    weak = shifts.weak
    c = weak.Bosons(weak.mz,weak.mw,weak.mh,4*weak.mp.pi/weak.e**2).counterterms()
    p = physical.inputs()
    ew = shifts.ct
    e,w,z,_,_ = ew.parameters(p)
    uv,finite = [ew.constants(p,pole) for pole in (True,False)]
    dE,dW,dZ = [weak.Terms(a,0,b) for a,b in zip(uv,finite)][:3]
    dE = dE/e+c['de_over_e']
    dW += c['dM2_W']
    dZ += c['dM2_Z']
    dc = (dW/w-dZ/z)/2
    ds = -w/(z-w)*dc
    return 2*(dE-ds-dc),2*weak.sw**2*ds,dZ


@lru_cache(None)
def neutrino_field(field):
    weak = shifts.weak
    mass = weak.fermions[field[-1]][0]
    p,v = shifts.shifts_neutrino.counterterm(mass,1)
    return weak.Terms(p,0,v)-shifts.shifts_neutrino.common(1)


@lru_cache(None)
def fractional(beam,field,energy,h3,h4):
    weak = shifts.weak
    prefactor,ds2,dZ = universal()
    correction = prefactor+neutrino_field(beam)+dZ/(energy**2-weak.z)
    if field in BEAMS:
        return correction+neutrino_field(field),0.
    m,partner,charge,t = weak.fermions[field]
    A,B = t-charge*weak.sw**2,-charge*weak.sw**2
    _,L,R = shifts.field_shifts(field,'EW')
    dA,dB = A*L-charge*ds2,B*R-charge*ds2
    beta = weak.mp.sqrt(1-4*m**2/energy**2)
    x,y = (1,1) if h3==h4 else (1-h3*beta,1+h3*beta)
    # Two external legs. Transfer the absorptive part to the convention
    # with real residues on the physical-spin side of the comparison.
    delta = cut(m,partner)[2]
    return correction+(x*dA+y*dB)/(x*A+y*B),float(delta*x*A/(x*A+y*B))


def combine(name,folder,beam,field,scale,variant):
    probes = [scan(name,folder,beam,field,scale,phase,variant) for phase in (False,True)]
    tables = {}
    for point in GRID:
        re,im = (data[point] for data in probes)
        soft = 0. if name=='nu' else shifts.soft_pair(field,'EW',point[0])
        out = tables[point] = {}
        for spin in sorted(re):
            if not spin:
                continue
            B,P,V,D = re[spin]
            BI,PI,VI,DI = im[spin]
            if B!=BI or D or DI:
                raise ValueError('Check Born projection and double pole')
            shift,phase = fractional(beam,field,point[0],*spin[2:])
            p,v = shifts.as_floats(shift,scale)
            values = B,P+2*B*p,PI,V+2*B*v,VI+2*B*phase,P,V,VI,2*B*p,2*B*v,2*B*phase
            err = abs(complex(values[1],PI)-B*soft)/re[()][0]
            if err>1.e-11 or not all(map(isfinite,values)):
                raise ValueError('Pole mismatch '+str((beam,field,scale,point,spin,err)))
            out[spin] = values
        out[()] = tuple(fsum(column) for column in zip(*out.values()))
    return tables


def run(args):
    if not (args.reuse or args.replay):
        physical.pair.four.prepare(args.mg.resolve(),args.ufo.resolve())
        populate()
    fixed = 'h1 h2 h3 h4 '
    key = 'beam field energy cosine mu '
    result = 'born ir_re ir_im re im'
    files = ['averaged','helicity','native-averaged','native-helicity','subtractions']
    with ExitStack() as stack:
        writers = {}
        for name in files:
            out = csv.writer(stack.enter_context(open(name+'.csv','w')),lineterminator='\n')
            header = key+(fixed if 'averaged' not in name else '')
            if name=='subtractions':
                header += 'bare_pole bare_re bare_im ct_pole ct_re phase'
            else:
                header += result
            out.writerow(header.split())
            writers[name] = out
        worst = {k:0. for k in ('scale','native')}
        physical_count = 0
        for name in SLOTS:
            if args.replay:
                folder = None
            elif args.reuse:
                folder, = Path(name,'SubProcesses').glob('P*_*')
            else:
                folder = compile_probe(name)
            for beam,field in channels(name):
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
        if physical_count!=396 or worst['scale']>1.e-10:
            raise ValueError('Incomplete coverage or inconsistent scale dependence')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='reuse compiled probes')
    group.add_argument('--replay',action='store_true',help='recover from saved logs')
    run(parser.parse_args())
