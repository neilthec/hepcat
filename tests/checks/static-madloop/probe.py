#!/usr/bin/env python3
"""Independent spacelike Pauli projection of MadLoop-generated vertices."""
import argparse
import csv
from itertools import product
from math import asinh, fsum, isfinite, pi, sqrt
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'pair-gluon-madloop'))
from pairs import decays, physical, MASS, GS

EW = {'topprobe':('t',6,'t','uct'), 'botprobe':('b',5,'b','dsb'),
      'tauprobe':('l',15,'ta-','eml')}
QCD = {'topg':('t',6,'t','uct'),'botg':('b',5,'b','dsb')}
PARTNER = dict(u='d',d='u',c='s',s='c',b='t',t='b')


def prepare(mg,ufo):
    physical.pair.four.prepare(mg.resolve(),ufo.resolve())
    # Only the auxiliary spectator has altered neutral interactions.
    # In a private model copy remove its Z, Goldstone and h exchanges.
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models/Probe')
    dest.mkdir()
    for path in src.glob('*.py'):
        shutil.copyfile(path,dest/path.name)
    # All local on-shell shifts are charge or chiral currents. Keep R2,
    # omit the UV terms for the isolated EW three-point projection.
    for key,end in [('particles','# Wavefunction renormalization'),
                    ('CT_parameters','# UV vertices'),
                    ('CT_vertices','# UV vertices'),
                    ('CT_couplings','# UV couplings')]:
        path = dest/(key+'.py')
        text = path.read_text()
        path.write_text(text[:text.index(end)])
    path = dest/'vertices.py'
    data = path.read_text().split('\n\n')
    keep = [v for v in data if not any('P.e__plus__, P.e__minus__, P.'+name+' ]'
                                      in v for name in ('Z','H','G0'))]
    if len(data)-len(keep)!=3:
        raise ValueError('Unexpected spectator model')
    path.write_text('\n\n'.join(keep))


def generate(name,field,pdg):
    process = f'generate {field} e- > {field} e- '
    if name in EW:
        mask = (f'(n==3)*(struct_pdgs.count(22)==1)*(struct_pdgs.count({pdg})==1)'
                f'*(struct_pdgs.count(-{pdg})==1)')
        commands = ['import model Probe-full',
                    process+'QED=2 QCD=0 [virt=QED] --loop_filter='+mask]
    else:
        commands = ['import model loop_qcd_qed_sm-full',
                    process+'/ z h g0 QED=2 QCD=0 [virt=QCD]']
    physical.pair.generate(name,commands)


def compile_probe(name):
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    counts = ('1 Born, 1 loops, 1 R2, 4 UV' if name in QCD else
              ('1 Born, 8 loops, 2 R2, 0 UV' if name=='tauprobe' else
               '1 Born, 22 loops, 4 R2, 0 UV'))
    if (counts not in Path(name+'.log').read_text() or
            not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected content in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE/'magnetic.f').read_text().replace('@PREFIX@',prefix)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,
                           stdout=log,stderr=subprocess.STDOUT)
    decays.neutral.vacuum.phase_probe(name,folder)
    return folder


def link_tensor(name,folder,col):
    lines = Path(name+'.build').read_text().splitlines()
    cmd, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    obj = Path('tensor.o').resolve()
    subprocess.run([cmd[0],'-I'+str(col/'modules'),'-c',str(HERE/'tensor.f90'),
                    '-o',str(obj)],check=True)
    for phase in (False,True):
        stem = 'CT_interface_phase' if phase else 'CT_interface'
        src = (folder/(stem+'.f')).read_text()
        start = src.index('      CALL CTSXCUT(')
        end = src.index('      RES(1)=NORMALIZATION',start)
        prefix = re.search(r'SUBROUTINE (ML5_\d+_)CTLOOP',src)[1]
        target = stem+'_quad'
        call = ('      CALL PROJECT_TENSOR('+prefix+'MPLOOPNUM,MU_R,NLOOPLINE,RANK,\n'
                '     $    PCT,M2LCT,RES,STABLE)\n')
        (folder/(target+'.f')).write_text(src[:start]+call+src[end:])
        subprocess.run([cmd[0],'-fPIC','-ffixed-line-length-132','-c',target+'.f'],
                       cwd=folder,check=True)
        link = cmd.copy()
        link[link.index('CT_interface.o')] = target+'.o'
        if phase:
            for unit in ('loop_matrix','mp_compute_loop_coefs'):
                link[link.index(unit+'.o')] = unit+'_phase.o'
        link[link.index('check')] = 'check_phase_quad' if phase else 'check_quad'
        link.extend([str(obj),'-L'+str(col),'-lcollier','-Wl,-rpath,'+str(col)])
        subprocess.run(link,cwd=folder,check=True)


def parameters(slot,flavor):
    values = physical.inputs()
    values.update(lamWS=0.,aS=GS**2/(4*pi))
    values[MASS[slot]] = values['ymtau' if slot=='l' else 'ym'+slot] = values[MASS[flavor]]
    if slot!='l':
        partner = PARTNER[slot]
        values[MASS[partner]] = values['ym'+partner] = values[MASS[PARTNER[flavor]]]
    return values


def scan(name,folder,flavor,p,slot,phase,quad,taus):
    tag = 'quad' if quad else 'native'
    raw = Path(f'static-{name}-{flavor}-{tag}-{int(phase)}.raw')
    if folder:
        card = Path(name,'Cards/MadLoopParams.dat')
        settings = dict(MLReductionLib=1,HelicityFilterLevel=0,
                        UseLoopFilter='.FALSE.',WriteOutFilters='.FALSE.',
                        CTModeInit=1,ImprovePSPoint=1,CTModeRun=4,
                        UseQPIntegrandForCutTools='.TRUE.')
        text = card.read_text()
        for key,value in settings.items():
            text,count = re.subn(r'(?m)^#'+key+'\n.*$','#'+key+'\n'+str(value),text)
            if count!=1:
                raise ValueError(key)
        card.write_text(text)
        card = card.with_name('param_card.dat')
        text = re.sub(r'(?m)# aS \(Note:.*$','# aS',card.read_text())
        card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+',r'\g<1>0.0',physical.set_card(text,p)))
        exe = './check'+('_phase' if phase else '')+('_quad' if quad else '')
        with raw.open('w') as log:
            subprocess.run([exe],cwd=folder,input=''.join(f'{t}\n' for t in taus),
                           text=True,check=True,stdout=log,stderr=subprocess.STDOUT)
    text = raw.read_text()
    lines = text.splitlines()
    record, = [r for r in lines if r.startswith('INPUT')]
    actual = list(map(float,record.split()[1:]))
    expected = [p[k] for k in [MASS[slot],'Me',MASS[slot],'Me','MZ','MW','MH','MU_R']]
    if actual[:-1]!=expected or abs(actual[-1]-GS)>1.e-14:
        raise ValueError('Inputs differ in '+str(raw))
    result = {}
    warnings = text.count('is unstable')
    for line in lines:
        if line.startswith('ALL'):
            tau = float(line.split()[2])
            if tau in result:
                raise ValueError('Duplicate transfer')
            rows = result[tau] = {}
        elif line.startswith('FIXED'):
            values = line.split()[1:]
            spin = tuple(map(int,values[:4]))
            if spin in rows or (quad and values[-1]!='120'):
                raise ValueError('Invalid probe '+str(raw))
            rows[spin] = tuple(map(float,values[4:8]))
    if list(result)!=taus or any(len(r)!=16 for r in result.values()) or (quad and warnings):
        raise ValueError('Incomplete scan or unstable numerator in '+str(raw))
    return result,warnings

def project(rows,mass_ratio,tau):
    electric,magnetic = [],[]
    for (a,b,c,d),(born,finite,pole,double) in rows.items():
        if a==-c and b==-d:
            bucket = electric
        elif a==b==c==d:
            bucket = magnetic
        else:
            if born:
                raise ValueError('Unexpected Born spin')
            continue
        if not born:
            raise ValueError('Missing Born projection')
        bucket.append((born,finite/born,pole/born,double/born))
    if len(electric)!=4 or len(magnetic)!=2:
        raise ValueError('Incomplete spin sectors')
    E = [fsum(v)/4 for v in zip(*electric)]
    M = [fsum(v)/2 for v in zip(*magnetic)]
    if abs(M[0]/E[0]/(2*tau*mass_ratio)**2-1)>1.e-8:
        raise ValueError('Electric/magnetic Born ratio')
    return tuple((a-b)/(2*(1+tau)) for a,b in zip(M[1:],E[1:]))


def extrapolate(values):
    """Neville interpolation at zero for successive halvings of tau."""
    if len(values)!=7:
        raise ValueError('Expected seven transfers')
    for order in range(1,6):
        values = [(2**order*b-a)/(2**order-1) for a,b in zip(values,values[1:])]
    a,b = values
    return (64*b-a)/63,abs(b-a)


def channel(name,folder,slot,flavor,writer):
    p = parameters(slot,flavor)
    sector = 'EW' if name in EW else 'QCD'
    mass = p[MASS[slot]]
    start = 2.e-5 if flavor=='t' and sector=='EW' else .04
    taus = [start/2**i for i in range(7)]
    probes = {(quad,phase):scan(name,folder,flavor,p,slot,phase,quad,taus)
              for quad,phase in product((True,False),repeat=2)}
    warning_count = sum(probes[False,phase][1] for phase in (False,True))
    values = []
    for tau in taus:
        sample = []
        for quad in (True,False):
            pair = [project(probes[quad,phase][0][tau],mass/p['Me'],tau)
                    for phase in (False,True)]
            v,pole,double = [complex(*components) for components in zip(*pair)]
            if quad:
                if not all(isfinite(abs(x)) for x in (v,pole,double)) or max(abs(pole),abs(double))>1.e-11:
                    raise ArithmeticError('Nonfinite result or residual pole')
                if sector=='QCD':
                    test = GS**2/(6*pi**2)*asinh(sqrt(tau))/sqrt(tau*(1+tau))
                    if abs(v-test)>1.e-11:
                        raise ArithmeticError('Finite-transfer QCD control')
                values.append(v)
            sample.extend((v.real,v.imag,abs(pole),abs(double)))
        writer.writerow([flavor,sector,tau,-4*mass**2*tau,*sample,warning_count])
    result,spread = extrapolate(values)
    if spread>1.e-11:
        raise ArithmeticError('Unstable extrapolation')
    print(flavor,sector,result,'spread',spread,'native warnings',warning_count,flush=True)
    return result,spread


def run(args):
    if not (args.reuse or args.replay):
        prepare(args.mg,args.ufo)
    results = {}
    with open('transfers.csv','w') as stream:
        writer = csv.writer(stream,lineterminator='\n')
        writer.writerow(('field sector tau q2 re im pole double_pole native_re native_im '
                         'native_pole native_double_pole native_scan_warnings').split())
        for name,(slot,pdg,field,flavors) in {**EW,**QCD}.items():
            folder = None
            if not args.replay:
                if not args.reuse:
                    generate(name,field,pdg)
                    folder = compile_probe(name)
                    link_tensor(name,folder,args.collier.resolve())
                else:
                    folder, = Path(name,'SubProcesses').glob('P*_*')
            for f in flavors:
                results[f,name in QCD] = channel(name,folder,slot,f,writer)
    with open('moments.csv','w') as stream:
        writer = csv.writer(stream,lineterminator='\n')
        writer.writerow('field mass ew_re ew_im gluon_re gluon_im ew_spread gluon_spread'.split())
        for f in 'emludcsbt':
            ew,de = results[f,False]
            g,dg = (0j,0.) if f in 'eml' else results[f,True]
            writer.writerow([f,physical.inputs()[MASS[f]],ew.real,ew.imag,g.real,g.imag,de,dg])


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    parser.add_argument('collier',type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='rerun already linked projects')
    group.add_argument('--replay',action='store_true',help='use saved raw logs')
    run(parser.parse_args())
