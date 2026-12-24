#!/usr/bin/env python3
"""Require each requested Compton crossing at all points, scales and helicities."""
import argparse
import csv
from itertools import product
import math
from pathlib import Path
from madloop import TASKS,GRID,v

HEADER='process field energy cosine mu h1 h2 h3 h4 born ew_ir_re ew_ir_im ew_re ew_im qcd_ir_re qcd_ir_im qcd_re qcd_im'.split()


def fields(index):
    process,anti,label=TASKS[index]
    for f in v.FIELDS[label]:
        yield process,f.upper() if anti else f


def spins(process):
    return tuple(product(*(tuple(2*x for x in v.SPINS[b]) if b else (-1,1)
                           for b in (process[0],None,process[1],None))))


def inspect(path,index):
    rows={}
    with path.open() as file:
        data=csv.reader(file)
        if next(data,None)!=HEADER:
            raise ValueError('Unexpected header '+str(path))
        for line in data:
            if len(line)!=len(HEADER):
                raise ValueError('Short or long record '+str(path))
            a,b,e,c,m,*values=line
            hs=values[:4]
            h=tuple(map(int,hs)) if any(hs) else ()
            key=(a,b,float(e),float(c),float(m),h)
            record=tuple(map(float,values[4:]))
            if key in rows or not all(map(math.isfinite,record)) or record[0]<0:
                raise ValueError('Repeated or invalid row '+str(key))
            rows[key]=record
    base=v.physical.inputs()['MZ']
    fixed=averages=0
    for a,b in fields(index):
        helicities=spins(a)
        divisor=2*len(v.SPINS[a[0]])
        for E,z in GRID:
            for mu in (base,2*base):
                prefix=(a,b,E,z,mu)
                avg=rows[prefix+((),)]
                if avg[0]<=0:
                    raise ValueError('Expected positive spin sum '+str(prefix))
                spin_sum=list(zip(*(rows[prefix+(h,)] for h in helicities)))
                if max(abs(math.fsum(c)/divisor-x) for c,x in zip(spin_sum,avg))>1.e-10*avg[0]:
                    raise ValueError('Wrong polarization average '+str(prefix))
                for h in (*helicities,()):
                    row=rows[prefix+(h,)]
                    if b.lower() in 'eml' and any(row[5:]):
                        raise ValueError('Strong contribution on a lepton '+str(prefix))
                    if mu!=base:
                        x=rows[(a,b,E,z,base,h)]
                        err=max(abs(value-x[k]-(math.log(4)*x[k-2] if k in (3,4,7,8) else 0))
                                for k,value in enumerate(row))
                        if err>1.e-9*avg[0]:
                            raise ValueError('Wrong scale variation '+str(prefix))
                fixed+=len(helicities)
                averages+=1
    if len(rows)!=fixed+averages:
        raise ValueError('Unexpected reactions or spins '+str(path))
    return fixed,averages


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('projects',nargs='+',type=Path)
    p.add_argument('--slots',type=int,nargs='+',choices=range(len(TASKS)),default=range(len(TASKS)))
    args=p.parse_args()
    results=[]
    if len(set(args.slots))!=len(args.slots):
        raise ValueError('Repeated project')
    for i in args.slots:
        files=[where/f'compton{i}.csv' for root in args.projects for where in (root,root/f'work-{i}')]
        path,=[path for path in files if path.is_file()]
        results.append(inspect(path,i))
    print(3*len(args.slots),'physical reactions,',sum(n for n,m in results),'fixed spins,',
          sum(m for n,m in results),'averages')


if __name__=='__main__':
    main()
