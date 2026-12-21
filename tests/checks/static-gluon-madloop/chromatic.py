#!/usr/bin/env python3
"""Independent spacelike chromomagnetic projection of MadLoop-generated vertices."""
import argparse
import csv
from itertools import product
from math import asinh, fsum, isfinite, pi, sqrt
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'pair-gluon-madloop'))
from pairs import decays, physical, MASS, GS

sys.path.insert(0,str(HERE.parent/'neutral-pair-madloop'))
import portal
sys.path.insert(0,str(HERE.parent/'static-madloop'))
import probe


def generate(name,slot,sector):
    pdg = 6 if slot=='t' else 5
    mask = (f'(n==3)*(struct_pdgs.count(21)==1)*(struct_pdgs.count({pdg})==1)'
            f'*(struct_pdgs.count(-{pdg})==1)*(loop_pdgs.count(21)=={int(sector=="QCD")})')
    probe.physical.pair.generate(name,['import model FullDecays-full',
        f'generate {slot} d > {slot} d QCD=2 QED=0 [virt={sector}] --loop_filter='+mask])

def compile_probe(name):
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    counts = ('1 Born, 1 loops, 1 R2, 0 UV' if name.endswith('_QCD') else
              '1 Born, 10 loops, 4 R2, 0 UV')
    if (counts not in Path(name+'.log').read_text() or
            not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected content in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE.parent/'static-madloop/magnetic.f').read_text().replace('@PREFIX@',prefix)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,
                           stdout=log,stderr=subprocess.STDOUT)
    decays.neutral.vacuum.phase_probe(name,folder)
    return folder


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
    expected = [p[k] for k in [MASS[slot],'MD',MASS[slot],'MD','MZ','MW','MH','MU_R']]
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

def channel(name,folder,slot,flavor,writer):
    p = portal.parameters('up' if slot=='t' else 'down','e',flavor,1)
    # Choose the lighter of the remaining two complete generations as
    # spectator.  This controls the boost in the magnetic projection.
    if p['MD'] > p['MS']:
        for old,new in zip('ud','cs'):
            for keys in (MASS,portal.YUK):
                i,j = keys[old],keys[new]
                p[i],p[j] = p[j],p[i]
    sector = 'QCD' if name.endswith('_QCD') else 'EW'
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
            pair = [probe.project(probes[quad,phase][0][tau],mass/p['MD'],tau)
                    for phase in (False,True)]
            v,pole,double = [complex(*components) for components in zip(*pair)]
            if quad:
                if not all(isfinite(abs(x)) for x in (v,pole,double)) or max(abs(pole),abs(double))>1.e-11:
                    raise ArithmeticError('Nonfinite result or residual pole')
                if sector=='QCD':
                    test = -GS**2/(48*pi**2)*asinh(sqrt(tau))/sqrt(tau*(1+tau))
                    if abs(v-test)>1.e-11:
                        raise ArithmeticError('Finite-transfer QCD control')
                values.append(v)
            sample.extend((v.real,v.imag,abs(pole),abs(double)))
        writer.writerow([flavor,sector,tau,-4*mass**2*tau,*sample,warning_count])
    result,spread = probe.extrapolate(values)
    if spread>1.e-11:
        raise ArithmeticError('Unstable extrapolation')
    print(flavor,sector,result,'spread',spread,'native warnings',warning_count,flush=True)
    return result,spread


def run(args):
    if not (args.reuse or args.replay):
        decays.prepare(args.mg.resolve(),args.ufo.resolve())
    results = {}
    with open('transfers.csv','w') as stream:
        writer = csv.writer(stream,lineterminator='\n')
        writer.writerow(('field sector tau q2 re im pole double_pole native_re native_im '
                         'native_pole native_double_pole native_scan_warnings').split())
        for slot,sector in product('tb',('QED','QCD')):
            name = slot+'_'+sector
            flavors = 'uct' if slot=='t' else 'dsb'
            folder = None
            if not args.replay:
                if not args.reuse:
                    generate(name,slot,sector)
                    folder = compile_probe(name)
                    probe.link_tensor(name,folder,args.collier.resolve())
                else:
                    folder, = Path(name,'SubProcesses').glob('P*_*')
            for f in flavors:
                results[f,sector=='QCD'] = channel(name,folder,slot,f,writer)
    with open('moments.csv','w') as stream:
        writer = csv.writer(stream,lineterminator='\n')
        writer.writerow('field mass ew_re ew_im gluon_re gluon_im ew_spread gluon_spread'.split())
        for f in 'udscbt':
            ew,de = results[f,False]
            g,dg = results[f,True]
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
