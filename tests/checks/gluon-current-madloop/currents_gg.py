#!/usr/bin/env python3
"""Independent MadLoop amplitudes for two gluons producing gA, gZ or gh."""
import csv
from itertools import product
from math import fsum, isfinite
from pathlib import Path
import re
import shutil
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
for folder in ('gluon-lepton-madloop','gluon-boson-madloop'):
    sys.path.insert(0,str(HERE.parent/folder))
from fusion import arguments,compile_probe,export,inputs,physical,scan,setup
from matched import link

SLOTS = {'gA':'g a','gZ':'g z','gh':'g h'}
COUNTS = {'gA':(36,6),'gZ':(72,24),'gh':(72,18)}
POINTS = ((300,.3),(500,-.4),(800,.27))
SPINS = {'gA':(-1,1),'gZ':(-1,0,1),'gh':(0,)}


def build(name):
    folder = compile_probe(name,SLOTS[name],COUNTS[name],
                           (HERE/'current.f').read_text(),flows=2)
    resources = folder/'MadLoop5_resources'
    flow, = resources.glob('*LoopColorFlowCoefs.dat')
    gram, = resources.glob('*LoopColorFlowMatrix.dat')
    labels = [row.split('expr. ')[-1] for row in flow.read_text().splitlines()
              if '# Coefficient' in row]
    if labels!=['1 Tr(1,2,3)','1 Tr(1,3,2)']:
        raise ValueError('Unexpected color order')
    if gram.read_text().split()!='7 -2 3 3 -2 7 3 3 EOF'.split():
        raise ValueError('Unexpected color metric')
    shutil.copyfile(flow,name+'.flows')
    shutil.copyfile(gram,name+'.gram')
    link(name,folder)
    return folder


def evaluate(name,folder,energy,angle,mode=4,shell=True):
    spins = list(product((-1,1),(-1,1),(-1,1),SPINS[name]))
    return scan(name,folder,1,energy,angle,mode,spins,shell)


def check(name,folder,energy,angle,raw):
    path,spins = evaluate(name,folder,energy,angle)
    text = path.read_text()
    for key,value in [('MLReductionLib',1),('CTModeRun',4),('UseLoopFilter','F'),
                      ('UseQPIntegrandForCutTools','T'),('HelicityFilterLevel',0)]:
        if not re.search(r'(?m)^ +> '+key+r'\s*=\s*'+str(value)+r'\s*$',text):
            raise ValueError('Unexpected '+key+' in '+str(path))
    p = inputs()
    mass = {'gA':0.,'gZ':p['MZ'],'gh':p['MH']}[name]
    expected = [0.,mass,p['MZ'],p['MW'],p['MH'],p['MT'],p['MZ'],p['aEWM1'],p['aS']]
    settings, = [line for line in text.splitlines() if line.startswith('INPUT')]
    if list(map(float,settings.split()[1:]))!=expected:
        raise ValueError('Unexpected inputs')
    answers = [s.split()[1:] for s in text.splitlines() if s.startswith('ANSWER')]
    if [int(s[0]) for s in answers]!=[-1,*range(1,len(spins)+1)]:
        raise ValueError('Incomplete scan in '+str(path))
    key = (name,energy,angle,p['MZ'])
    total,slots,rows = None,[],[]
    for index,*values,status in answers:
        if int(status)!=120 or not all(map(isfinite,map(float,values))):
            raise ValueError('Failed reduction in '+str(path))
        born,sq,sp,dp,*amps = map(float,values)
        if born or sq<0:
            raise ValueError('Unexpected Born or square in '+str(path))
        if index=='-1':
            total = (sq,sp,dp)
            continue
        pol = tuple(2*h for h in spins[int(index)-1])
        a = [complex(*amps[i:i+2]) for i in (0,2,4)]
        b = [complex(*amps[i:i+2]) for i in (6,8,10)]
        # Tr(T^a T^b T^c) = (d^abc + i f^abc)/4.
        d = [(x+y)/4 for x,y in zip(a,b)]
        f = [1j*(x-y)/4 for x,y in zip(a,b)]
        def color(i,j):
            return (40/3*d[i].conjugate()*d[j]+24*f[i].conjugate()*f[j]).real
        calc = color(0,0),2*color(0,1),color(1,1)+2*color(0,2)
        data = sq,sp,dp
        if max(abs(x/64-y) for x,y in zip(calc,data))>1.e-12*max(map(abs,calc)):
            raise ValueError('Incorrect color projection in '+str(path))
        if max(map(abs,d[1:]+f[1:]))>1.e-15:
            raise ValueError('Nonzero pole in '+str(path))
        if (name=='gA' and abs(f[0])>1.e-15) or (name=='gh' and abs(d[0])>1.e-15):
            raise ValueError('Color selection in '+str(path))
        raw.writerow([*key,*pol,*amps,*data])
        rows.append([*key,*pol,d[0].real,d[0].imag,f[0].real,f[0].imag,64*sq])
        slots.append(data)
    for entries,native in zip(zip(*slots),total):
        if abs(fsum(entries)/4-native)>1.e-11*max(map(abs,entries)):
            raise ValueError('Incorrect spin sum in '+str(path))
    return rows,[*key,total[0]]


def run(args):
    if not (args.replay or args.reuse):
        physical.pair.four.prepare(args.mg.resolve(),args.ufo.resolve())
        setup()
        for name,process in SLOTS.items():
            export(name,process)
    with (open('averaged.csv','w') as avg,open('helicity.csv','w') as spin,
          open('coefficients.csv','w') as coeff,open('flows.csv','w') as trace):
        a,h,c,t = (csv.writer(f,lineterminator='\n') for f in (avg,spin,coeff,trace))
        key = 'pair energy cosine mu '
        a.writerow((key+'square').split())
        key += 'h1 h2 h3 h4 '
        h.writerow((key+'square').split())
        c.writerow((key+'d_re d_im f_re f_im square').split())
        t.writerow(key.split()+[i+'_'+x for i in ('abc','acb')
                               for x in ('re','im','pole_re','pole_im','double_re','double_im')]
                   +['square','pole','double'])
        for name in SLOTS:
            folder = None if args.replay else build(name)
            for energy,angle in POINTS:
                rows,total = check(name,folder,energy,angle,t)
                a.writerow(total)
                c.writerows(rows)
                h.writerows([*row[:8],row[-1]] for row in rows)
                print(name,energy,total[-1],flush=True)


if __name__=='__main__':
    run(arguments(__doc__))
