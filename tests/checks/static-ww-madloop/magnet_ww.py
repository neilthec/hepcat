#!/usr/bin/env python3
"""Spacelike MadLoop projection of electromagnetic W moments."""
import argparse
import csv
from itertools import product
from math import fsum, isfinite, pi
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'static-madloop'))
import probe

NAME = 'vertex'


def generate(mg,ufo):
    probe.decays.prepare(mg.resolve(),ufo.resolve())
    mask = '(struct_pdgs.count(22)==1)*(struct_pdgs.count(24)==1)*(struct_pdgs.count(-24)==1)'
    probe.physical.pair.generate(NAME,['import model FullDecays-full',
        'generate w- e- > w- e- QED=2 QCD=0 [virt=QED] --loop_filter='+mask])


def compile_probe():
    folder, = Path(NAME,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    counts = '4 Born, 48 loops, 13 R2, 0 UV'
    if (counts not in Path(NAME+'.log').read_text() or
            'NLOOPS=48, NLOOPGROUPS=31, NCTAMPS=13' not in source or
            not re.search(r'NCOMB\s*=\s*36\b',source)):
        raise ValueError('Unexpected content in '+NAME)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    # Keep the photon tree only in the interference. The loop filter
    # already selected the W pair vertex with an external photon.
    for file in ['born_matrix.f','helas_calls_ampb_1.f','mp_helas_calls_ampb_1.f']:
        path = folder/file
        text = path.read_text()
        if 'FFV1_0(W(1,2),W(1,4),W(1,5),GC_3,AMP(1))' not in text:
            raise ValueError('Unexpected photon exchange')
        if file.startswith('mp_') and text.count('R2_AWW')!=13:
            raise ValueError('Unexpected rational vertices')
        line = '      AMP(2:4)=0'
        if line not in text:
            text,count = re.subn(r'(?m)^      CALL .*AMP\(4\)\)$',lambda m:m[0]+'\n'+line,text)
            if count!=1:
                raise ValueError('Born projection')
            path.write_text(text)
    driver = (HERE.parent/'static-madloop/magnetic.f').read_text().replace('@PREFIX@',prefix)
    driver = driver.replace('HELC(4,16)','HELC(4,36)').replace('DO H=1,16','DO H=1,36')
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(NAME+'.build').open('w') as log:
        for cwd,target in ((Path(NAME,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    probe.decays.neutral.vacuum.phase_probe(NAME,folder)
    return folder


def scan(folder,scale,phase,taus):
    model = probe.physical.inputs()
    model.update(lamWS=0.,aS=probe.GS**2/(4*pi))
    model['MU_R'] *= scale
    tag = 'native'
    raw = Path(f'ww-{scale}-{tag}-{int(phase)}.raw')
    if folder:
        card = Path(NAME,'Cards/MadLoopParams.dat')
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
        card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+',r'\g<1>0.0',probe.physical.set_card(text,model)))
        exe = './check'+('_phase' if phase else '')
        with raw.open('w') as log:
            subprocess.run([exe],cwd=folder,input=''.join(f'{t}\n' for t in taus),
                           text=True,check=True,stdout=log,stderr=subprocess.STDOUT)
    text = raw.read_text()
    lines = text.splitlines()
    record, = [r for r in lines if r.startswith('INPUT')]
    actual = list(map(float,record.split()[1:]))
    expected = [model[k] for k in ['MW','Me','MW','Me','MZ','MW','MH','MU_R']]
    if actual[:-1]!=expected or abs(actual[-1]-probe.GS)>1.e-14:
        raise ValueError('Inputs differ in '+str(raw))
    for k,v in [('MLReductionLib',1),('CTModeRun',4),('ImprovePSPoint',1),
                ('HelicityFilterLevel',0),('UseLoopFilter','F'),('UseQPIntegrandForCutTools','T')]:
        if not re.search(r'(?m)^ +> '+k+r'\s*=\s*'+str(v)+r'\s*$',text):
            raise ValueError('Unexpected '+k+' in '+str(raw))
    result,sums = {},{}
    warnings = text.count('is unstable')
    for line in lines:
        if line.startswith('ALL'):
            tau = float(line.split()[2])
            if tau in result:
                raise ValueError('Duplicate transfer')
            if line.split()[-1]!='120':
                raise ValueError('Unstable spin sum')
            sums[tau] = list(map(float,line.split()[3:7]))
            rows = result[tau] = {}
        elif line.startswith('FIXED'):
            values = line.split()[1:]
            spin = tuple(map(int,values[:4]))
            if spin in rows or values[-1]!='120':
                raise ValueError('Invalid probe '+str(raw))
            rows[spin] = tuple(map(float,values[4:8]))
    if list(result)!=taus or any(len(r)!=36 for r in result.values()) or warnings:
        raise ValueError('Incomplete scan or unstable numerator in '+str(raw))
    for t,slots in result.items():
        for total,column in zip(sums[t],zip(*slots.values())):
            if not isfinite(total) or abs(fsum(column)/6-total)>1.e-10*sums[t][0]:
                raise ValueError('Unexpected spin sum')
    return result,warnings

def project(rows,tau):
    slots = [[],[],[]]
    for (a,b,c,d),(born,V,P,D) in rows.items():
        if a==-c and b==-d:
            group = 0 if a else 1
        elif (a==0 or c==0) and a+c==b==d:
            group = 2
        else:
            if born:
                raise ArithmeticError("Unexpected Born slot")
            continue
        if not born:
            raise ArithmeticError("Missing projection")
        slots[group].append((born,V/(2*born),P/(2*born),D/(2*born)))
    if [len(s) for s in slots]!=[4,2,4]:
        raise ArithmeticError("Incomplete projections")
    T,L,M = [[fsum(x)/len(x) for x in zip(*slot)] for slot in slots]
    if abs(L[0]/T[0]-(1-2*tau)**2)>1.e-9:
        raise ArithmeticError("Electric tree normalization")
    return [(2*(m-t),(1-2*tau)*(l-t)/(2*tau)) for t,l,m in zip(T[1:],L[1:],M[1:])],(T,L,M)

def estimate(values):
    """Intercept with t and t log t corrections, using t=2^(-j)."""
    estimates = []
    for i in range(2,len(values)):
        x,y,z = values[i-2:i+1]
        estimates.append(x-4*y+4*z)
    return estimates


def analyze(folder):
    taus = [2.**(-j) for j in range(11,31)]
    rows = []
    model = probe.physical.inputs()
    for scale in (1,2):
        mu = model["MU_R"]*scale
        runs = [scan(folder,scale,phase,taus) for phase in (False,True)]
        if any(n for _,n in runs):
            raise ArithmeticError("Unstable native reduction")
        series = []
        for t in taus:
            a,b = [project(result[t],t) for result,_ in runs]
            E,L,M = a[1]
            ratio = M[0]/E[0]
            if abs(ratio/(8*t**2*(model["MW"]/model["Me"])**2)-1)>1.e-7:
                raise ArithmeticError("Magnetic tree normalization")
            if any(x[0]!=y[0] for x,y in zip(a[1],b[1])):
                raise ArithmeticError("Born projection disagreement")
            values = []
            for j in range(3):
                dipole,raw = [complex(x,y) for x,y in zip(a[0][j],b[0][j])]
                values.extend([dipole,(raw-t*dipole)/(1+t)])
            if not all(isfinite(abs(x)) for x in values) or any(values[-2:]):
                raise ArithmeticError("Invalid interference or double pole")
            projections = [x for X,Y in zip(a[1],b[1]) for x in (X[0],X[1],Y[1],X[2],Y[2])]
            rows.append([mu,t,-4*model["MW"]**2*t,*projections,
                         *(v for u in values[:4] for v in (u.real,u.imag))])
            series.append(values[:4])
        yield mu,taus,series,rows



def report(args):
    if args.replay:
        folder = None
    elif args.reuse:
        folder, = Path(NAME,'SubProcesses').glob('P*_*')
    else:
        generate(args.mg,args.ufo)
        folder = compile_probe()
    table = []
    controls = []
    for mu,taus,series,rows in analyze(folder):
        for i,end in enumerate((30,24)):
            # The LL-TT subtraction loses digits as 1/tau, so keep
            # intermediate transfers for the quadrupole.
            values = [v[i] for v in series]
            poles = [v[i+2] for v in series]
            fit = estimate(values)
            cutoff = end-11
            candidates = fit[cutoff-5:cutoff-1]
            final = sum(candidates)/4
            residual = max(map(abs,estimate(poles)[cutoff-5:cutoff-1]))
            linear = 2*values[cutoff]-values[cutoff-1]
            checks = [*candidates,linear,fit[cutoff-6]]
            spread = max(abs(x-final) for x in checks)
            if not all(isfinite(x) for x in (abs(final),spread,residual)):
                raise ArithmeticError("Nonfinite moments")
            if spread>1.e-8 or residual>1.e-8:
                raise ArithmeticError("Unresolved extrapolation")
            controls.append([mu,('dipole','quadrupole')[i],final,spread,residual])
            for j in range(len(fit)):
                table.append([mu,controls[-1][1],taus[j+2],fit[j].real,fit[j].imag,
                              int(cutoff-5<=j<cutoff-1)])
    with open('transfers.csv','w') as f:
        writer = csv.writer(f,lineterminator='\n')
        columns = [a+'_'+b for a,b in product(('TT','LL','TL'),('born','re','im','pole_re','pole_im'))]
        writer.writerow(['mu','tau','q2',*columns,'dipole_re','dipole_im','quadrupole_re',
                         'quadrupole_im','d_pole_re','d_pole_im','q_pole_re','q_pole_im'])
        writer.writerows(rows)
    with open('windows.csv','w') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow('mu moment tau_min re im used'.split())
        writer.writerows(table)
    with open('moments.csv','w') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow('mu moment re im window_spread pole_max scale_change diagnostic'.split())
        for j,(mu,name,value,spread,pole) in enumerate(controls):
            difference = abs(value-controls[(j+2)%4][2])
            diagnostic = max(spread,pole,difference)
            if diagnostic>1.e-8:
                raise ArithmeticError("Failed scale check")
            row = [mu,name,value.real,value.imag,spread,pole,difference,diagnostic]
            writer.writerow(row)
            print(*row)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='repeat the existing scan')
    group.add_argument('--replay',action='store_true',help='repeat the projection from raw logs')
    report(parser.parse_args())
