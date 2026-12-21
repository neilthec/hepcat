#!/usr/bin/env python3
"""Independent color-singlet electroweak four-point loop amplitudes."""
import csv
from itertools import product
from math import fsum, isfinite
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
for folder in ('gluon-lepton-madloop','gluon-boson-madloop'):
    sys.path.insert(0,str(HERE.parent/folder))
from fusion import arguments, compile_probe, export, inputs, physical, scan, setup
from matched import link
from logkind import relink


POINTS = ((300,.3),(500,-.4),(800,.27))
SPINS = dict(A=(-1,1), Z=(-1,0,1), h=(0,))
NAMES = 'AAAA AAAZ AAAh AAZZ AAZh AAhh AZZZ AZZh AZhh Ahhh ZZZh Zhhh'.split()

COUNTS = dict(AAAA=(216,10),AAAZ=(216,10),AAAh=(210,0),AAZZ=(260,20),
              AAZh=(288,0),AAhh=(260,20),AZZZ=(348,40,6),AZZh=(410,0),
              AZhh=(416,42,12),Ahhh=(342,0),ZZZh=('666(+12)',0),Zhhh=(648,0))

def compile_channel(name,final,counts,masses=None,symmetry=1):
    initial = len(SPINS[name[0]])*len(SPINS[name[1]])
    folder = compile_probe(name,final,counts,(HERE/'pair.f').read_text(),
                           symmetry,incoming=' '.join(name[:2]).lower(),
                           order='QED',initial_count=initial,required_masses=masses)
    link(name,folder)
    if len(counts)==3 and counts[2]:
        relink(name,folder)
    return folder


def read(name,folder,energy,angle,spin_choices,initial,symmetry,raw,key,masses,typed=False):
    path,spins = scan(name,folder,1,energy,angle,4,spin_choices,shell=True,typed=typed)
    text = path.read_text()
    for label,value in [('MLReductionLib',1),('CTModeRun',4),('UseLoopFilter','F'),
                        ('UseQPIntegrandForCutTools','T'),('HelicityFilterLevel',0)]:
        if not re.search(r'(?m)^ +> '+label+r'\s*=\s*'+str(value)+r'\s*$',text):
            raise ValueError('Unexpected '+label+' in '+str(path))
    p = inputs()
    expected = [*masses,p['MZ'],p['MW'],p['MH'],p['MT'],p['MZ'],p['aEWM1'],p['aS']]
    settings, = [line for line in text.splitlines() if line.startswith('INPUT')]
    if list(map(float,settings.split()[1:]))!=expected:
        raise ValueError('Unexpected inputs')
    answers = [s.split()[1:] for s in text.splitlines() if s.startswith('ANSWER')]
    if [int(s[0]) for s in answers]!=[-1,*range(1,len(spins)+1)]:
        raise ValueError('Incomplete scan in '+str(path))
    total,slots,rows = None,[],{}
    for index,*values,status in answers:
        if int(status)!=120 or not all(map(isfinite,map(float,values))):
            raise ValueError('Failed reduction in '+str(path))
        born,sq,sp,dp,*amps = map(float,values)
        if born or sq<0:
            raise ValueError('Unexpected Born or square in '+str(path))
        if index=='-1':
            total = (sq,sp,dp)
            continue
        pol = spins[int(index)-1]
        a,b,c = [complex(*amps[i:i+2]) for i in (0,2,4)]
        calc = abs(a)**2,2*(a.conjugate()*b).real,abs(b)**2+2*(a.conjugate()*c).real
        data = sq,sp,dp
        if max(abs(x/symmetry-y) for x,y in zip(calc,data))>1.e-12*max(map(abs,calc)):
            raise ValueError('Incorrect color projection in '+str(path))
        raw.writerow([*key,*pol,*amps,*data])
        rows[pol] = (a,b,c)
        slots.append(data)
    for entries,native in zip(zip(*slots),total):
        if abs(fsum(entries)/initial-native)>1.e-11*max(map(abs,entries)):
            raise ValueError('Incorrect spin sum in '+str(path))
    return rows,total


def header(key):
    return key+'h1 h2 h3 h4 re im pole_re pole_im double_re double_im square pole double'.split()


def mass(species):
    p = inputs()
    return [dict(A=0.,Z=p['MZ'],h=p['MH'])[q] for q in species]


def symmetry(name):
    return 2 if name[2]==name[3] else 1


def build(name):
    return compile_channel(name,' '.join(name[2:]).lower(),COUNTS[name],
                           'MU MD MS MC MB MT ME MM MTA MW'.split(),symmetry(name))


def probe(name,folder,energy,angle,trace,typed=False):
    key = (name,energy,angle,inputs()['MZ'])
    spin = list(product(*(SPINS[p] for p in name)))
    initial = len(SPINS[name[0]])*len(SPINS[name[1]])
    rows,total = read(name,folder,energy,angle,spin,initial,symmetry(name),trace,key,mass(name),typed)
    return key,rows,total

def run(args):
    if not (args.replay or args.reuse):
        physical.pair.four.prepare(args.mg.resolve(),args.ufo.resolve())
        setup()
    with (open('averaged.csv','w') as avg,open('helicity.csv','w') as spin,
          open('coefficients.csv','w') as coeff,open('flows.csv','w') as trace,
          open('ordinary-flows.csv','w') as native):
        a,h,c,t = (csv.writer(f,lineterminator='\n') for f in (avg,spin,coeff,trace))
        key = 'process energy cosine mu'.split()
        a.writerow(key+['square'])
        t.writerow(header(key))
        diagnostic = csv.writer(native,lineterminator='\n')
        diagnostic.writerow(header(key))
        key += 'h1 h2 h3 h4'.split()
        h.writerow(key+['square'])
        c.writerow(key+'re im pole_re pole_im double_re double_im square'.split())
        for name in NAMES:
            if not (args.replay or args.reuse):
                export(name,' '.join(name[2:]).lower(),' '.join(name[:2]).lower(),'QED')
            folder = None if args.replay else build(name)
            for E,z in POINTS:
                typed = len(COUNTS[name])==3 and COUNTS[name][2]!=0
                if typed:
                    probe(name,folder,E,z,diagnostic)
                k,rows,raw = probe(name,folder,E,z,t,typed)
                squares = []
                for slot,(value,pole,double) in rows.items():
                    square = abs(value)**2
                    row = [*k,*(2*i for i in slot)]
                    h.writerow(row+[square])
                    c.writerow(row+[value.real,value.imag,pole.real,pole.imag,double.real,
                                    double.imag,square])
                    squares.append(square)
                    if abs(pole)+abs(double)>1.e-13:
                        raise ValueError('Pole in '+str((k,slot,pole,double)))
                average = fsum(squares)/(len(SPINS[name[0]])*len(SPINS[name[1]]))
                a.writerow([*k,average])
                print(name,E,average,flush=True)


if __name__=='__main__':
    run(arguments(__doc__))
