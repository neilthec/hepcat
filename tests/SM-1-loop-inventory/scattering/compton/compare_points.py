#!/usr/bin/env python3
"""Compare physical Compton spin projections with a direct MadLoop grid."""
import argparse
import csv
from itertools import product
import math
from pathlib import Path
import runpy
import subprocess

MZ = 91.29214308315318
ANGLES = {500:.4,800:-.27}
AXES = {'G':(-2,2),'A':(-2,2),'Z':(-2,0,2),'W+':(-2,0,2),'W-':(-2,0,2),'h':(0,)}
SLOTS = tuple(product((x+y for x,y in product('AZh',repeat=2)),
                      (False,True),('eml','uct','dsb')))
COLUMNS = 'process field energy cosine mu h1 h2 h3 h4 born ew_ir_re ew_ir_im ew_re ew_im qcd_ir_re qcd_ir_im qcd_re qcd_im'.split()


def check(test,message):
    if not test:
        raise ValueError(message)


def columns(pair):
    return COLUMNS+(['qcd_double_re','qcd_double_im'] if 'G' in pair else [])


def sample(pair,field,row):
    check(len(row)==len(columns(pair)) and row[:2]==[pair,field], 'Wrong spin grid or species')
    e,z,mu=map(float,row[2:5])
    factor=1 if mu<1.5*MZ else 2
    check(e in ANGLES and z==ANGLES[e] and abs(mu-factor*MZ)<1e-9, 'Wrong angle or scale')
    spin=tuple(map(int,row[5:9])) if any(row[5:9]) else (0,0,0,0)
    values=tuple(map(float,row[9:]))
    check(all(map(math.isfinite,values)), 'Nonfinite spin projection')
    return (e,factor,spin),values


def spin_states(field):
    if field.lower() in ('ne','nm','nl'):
        return (1,) if field[0]=='N' else (-1,)
    return (-1,1)


def load(pair,field,rows,final=None,inverse=False):
    first,last=pair.split('_') if '_' in pair else pair
    beam=spin_states(field)
    daughter=spin_states(final or field)
    grid={}
    for row in rows:
        k,data=sample(pair,field,row)
        check(k not in grid,'Repeated spin projection')
        grid[k]=data
    if inverse:
        spins=list(product(beam,daughter,AXES[first],AXES[last]))
        initial=len(beam)*len(daughter)
    else:
        spins=list(product(AXES[first],beam,AXES[last],daughter))
        initial=len(beam)*len(AXES[first])
    check(set(grid)==set(product(ANGLES,(1,2),spins+[(0,0,0,0)])),'Missing or wrong spin projections')
    for e,factor in product(ANGLES,(1,2)):
        average=grid[e,factor,(0,0,0,0)]
        check(average[0]>0,'Nonpositive Born normalization')
        for i,value in enumerate(average):
            summed=math.fsum(grid[e,factor,h][i] for h in spins)/initial
            check(abs(value-summed)<1e-9*average[0], 'Inconsistent spin average')
    return grid


def compare(pair,field,numerical,reference):
    worst=0.
    for k,x in numerical.items():
        y=reference[k]
        norm=reference[k[0],k[1],(0,0,0,0)][0]
        for name,p,q in zip(columns(pair)[9:],x,y):
            err=abs(p-q)/norm
            if err>worst:
                worst=err
                witness=(k,name,p,q,norm)
    check(worst<1e-8, f'{pair} {field} maximum error {worst}, sample {witness if worst else None}')
    return worst


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('executable',type=Path)
    p.add_argument('models',type=Path)
    p.add_argument('reference',type=Path)
    group=p.add_mutually_exclusive_group()
    group.add_argument('--charged-vector',action='store_true')
    group.add_argument('--gluons',action='store_true')
    p.add_argument('slot',type=int)
    p.add_argument('out',type=Path)
    args=p.parse_args()
    inverse=False
    if args.charged_vector or args.gluons:
        path='compton-g' if args.gluons else 'compton-w'
        module=runpy.run_path(str(Path(__file__).resolve().parents[1]/path/'order.py'))
        tasks=module['TASKS']
        check(0<=args.slot<len(tasks),'Invalid boson scattering task')
        inverse=args.gluons and module['annihilation'](tasks[args.slot][0])
        reactions=tasks[args.slot]
    else:
        check(0<=args.slot<len(SLOTS),'Invalid neutral task')
        pair,anti,species=SLOTS[args.slot]
        reactions=[(pair[0],x,pair[1],x) for x in (species.upper() if anti else species)]
    species=[x[0 if inverse else 1] for x in reactions]
    with args.reference.open() as stream:
        rows=csv.reader(stream)
        check(next(rows)==columns('G' if args.gluons else ''),'Wrong reference header')
        rows=list(rows)
    check({r[1] for r in rows}==set(species),'Unexpected MadLoop fields')
    args.out.mkdir(exist_ok=True,parents=True)
    results=[]
    for legs in reactions:
        if inverse:
            field,final,a,b=legs
        else:
            a,field,b,final=legs
        anti=field[0].isupper()
        order=a+'_'+b
        pair=order if args.charged_vector or args.gluons else a+b
        actual=args.out/(field+'-anti.tsv' if anti else field+'-particle.tsv')
        with actual.open('w') as stream:
            command=[args.executable,args.models,order,field]
            if inverse:
                command.append('inverse')
            subprocess.run(command,stdout=stream,check=True)
        with actual.open() as stream:
            def rows_from_client():
                for row in csv.reader(stream,delimiter='\t'):
                    if row[:1]!=['grid']:
                        continue
                    check(row[1]==order, 'Unexpected boson directions')
                    yield [pair]+row[2:]
            x=load(pair,field,rows_from_client(),final,inverse)
        y=load(pair,field,(r for r in rows if r[1]==field),final,inverse)
        worst=compare(pair,field,x,y)
        results.append((' '.join([*legs[:2],'->',*legs[2:]]),'compared',worst,len(x)-4,4))
        print(*results[-1],flush=True)
    with (args.out/'points.tsv').open('w') as stream:
        writer=csv.writer(stream,delimiter='\t',lineterminator='\n')
        writer.writerow('process status max_scaled_error fixed_spin_count average_count'.split())
        writer.writerows(results)


if __name__=='__main__':
    main()
