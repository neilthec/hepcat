#!/usr/bin/env python3
"""Compare all physical spin coefficients of inverse neutral annihilation."""
import argparse
import csv
from itertools import product
import math
from pathlib import Path
import subprocess

from order import TASKS,GRID,HEADER,spins

MZ=91.29214308315318


def table(legs,rows):
    q,_,f,_=legs
    active=set(spins(legs))
    events={}
    for row in rows:
        if len(row)!=len(HEADER) or row[:2]!=[q,f]:
            raise ValueError('Wrong columns, beam or daughter')
        E,z,mu=map(float,row[2:5])
        if (E,z) not in GRID or not math.isfinite(mu):
            raise ValueError('Unexpected energy or angle')
        scale=round(mu/MZ)
        if scale not in (1,2) or abs(mu-scale*MZ)>1.e-9:
            raise ValueError('Unexpected scale')
        hs=tuple(map(int,row[5:9])) if any(row[5:9]) else ()
        if hs==(0,)*4:
            hs=()
        key=(E,z,scale,hs)
        values=tuple(map(float,row[9:]))
        if key in events or not all(map(math.isfinite,values)):
            raise ValueError('Repeated or nonfinite row '+str(key))
        events[key]=values
    expected={(E,z,k,h) for (E,z),k,h in product(GRID,(1,2),active|{()})}
    if set(events)!=expected:
        raise ValueError('Missing or extra point '+str((legs,set(events)^expected)))
    for (E,z),k in product(GRID,(1,2)):
        avg=events[E,z,k,()]
        if not avg[0]>0:
            raise ValueError('Nonpositive Born norm')
        summed=zip(*(events[E,z,k,h] for h in active))
        if max(abs(math.fsum(col)/4-x) for col,x in zip(summed,avg))>1.e-9*avg[0]:
            raise ValueError('Incorrect spin average')
    return events


def compare(legs,client,reference):
    worst=0.
    for key,terms in client.items():
        norm=reference[key[:3]+((),)][0]
        for name,x,y in zip(HEADER[9:],terms,reference[key]):
            error=abs(x-y)/norm
            if error>worst:
                sample=legs,key,name,x,y,norm
                worst=error
    if worst>=1.e-8:
        raise ValueError('Discrepant projection '+str((worst,sample)))
    return worst


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable',type=Path)
    parser.add_argument('models',type=Path)
    parser.add_argument('directory',type=Path)
    parser.add_argument('slot',type=int,choices=range(len(TASKS)))
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    path=args.directory
    if path.is_dir():
        leaf=f'ql{args.slot}.csv'
        path=path/leaf if (path/leaf).is_file() else path/f'work-{args.slot}'/leaf
    with path.open() as stream:
        rows=csv.reader(stream)
        if next(rows,None)!=HEADER:
            raise ValueError('Wrong MadLoop reference header')
        records=list(rows)
    if {tuple(r[:2]) for r in records}!={(q,f) for q,_,f,_ in TASKS[args.slot]}:
        raise ValueError('Unexpected flavor assignments')
    args.out.mkdir(parents=True,exist_ok=True)
    summary=[]
    for legs in TASKS[args.slot]:
        q,antiquark,f,antilepton=legs
        reference=table(legs,(r for r in records if r[:2]==[q,f]))
        probe=args.out/(q+'-'+f+'.tsv')
        with probe.open('w') as stream:
            subprocess.run([args.executable,args.models,q,f],stdout=stream,check=True)
        with probe.open() as stream:
            rows=csv.reader(stream,delimiter='\t')
            client=table(legs,(r[1:] for r in rows if r[:1]==['grid']))
        result=compare(legs,client,reference)
        summary.append((f'{q} {antiquark} -> {f} {antilepton}','compared',result,len(client)-4,4))
        print(*summary[-1],flush=True)
    with (args.out/'points.tsv').open('w') as stream:
        writer=csv.writer(stream,lineterminator='\n',delimiter='\t')
        writer.writerow('process status max_scaled_error fixed_spin_count average_count'.split())
        writer.writerows(summary)


if __name__=='__main__':
    main()
