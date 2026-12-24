#!/usr/bin/env python3
"""Match independent signed and MadLoop projections of massive transfers."""
from itertools import product
from pathlib import Path
import argparse
import csv
import math
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'charged-fks'))
from charged_channels import channels

KEY='beam field energy cosine mu h1 h2 h3 h4'.split()
VALUES='born ir_re ir_im re im'.split()


def read(path):
    result={}
    with path.open() as stream:
        rows=csv.reader(stream)
        if next(rows,None)!=KEY+VALUES:
            raise ValueError('Missing or incomplete scan '+str(path))
        for row in rows:
            spin=tuple(int(x) for x in row[5:9] if x)
            key=tuple(row[:2])+tuple(map(float,row[2:5]))+spin
            values=tuple(map(float,row[9:]))
            if (len(key) not in (5,9) or len(values)!=5 or key in result or
                    not all(map(math.isfinite,values))):
                raise ValueError('Duplicate or invalid point '+str(key))
            result[key]=values
    return result


def mg_slot(folder,index):
    name='charged'+str(index)+'.csv'
    path=folder/name
    if not path.is_file():
        path=folder/f'work-{index}'/name
    return read(path)


def merge(args):
    reference,spin={},{}
    for index in args.slots:
        ew=mg_slot(args.madloop,index if index<12 else index+8)
        ref=read(args.signed/str(index)/'reference.csv')
        if len(ew)!=(612 if 4<=index<12 else 204) or set(ref)!={k for k in ew if len(k)==9}:
            raise ValueError('Incomplete signed or unpolarized grid in slot '+str(index))
        if set(ew)&set(spin):
            raise ValueError('Repeated process')
        reference.update(ref)
        if index<4 or index>=12:
            spin.update(ew)
            continue
        qcd=mg_slot(args.madloop,index+8)
        if set(qcd)!=set(ew):
            raise ValueError('Missing QCD point')
        for k,(born,*shift) in ew.items():
            check,*correction=qcd[k]
            if abs(born-check)>1.e-10*ew[k[:5]][0]:
                raise ValueError('Different Born terms '+str(k))
            spin[k]=born,*(x+y for x,y in zip(shift,correction))
    rates={k:v for k,v in spin.items() if len(k)==5}
    probes={(a,b) for i,(a,b,_,_) in enumerate(channels())
            if (0 if b.lower() in 'eml' else 4 if b.lower() in 'uct' else 8)+i%4 in args.slots}
    for i,label in enumerate(('eml','EML'),12):
        if i in args.slots:
            probes.update((f,f) for f in label)
    if {(k[0],k[1]) for k in rates}!=probes or len(rates)!=4*len(probes):
        raise ValueError('Expected all requested physical crossings')
    worst=0.
    for k,v in rates.items():
        projected=[]
        for h in product((-1,1),repeat=4):
            line=k+h
            x=spin[line]
            b,*amp=reference[line]
            y=[b*b,*(2*b*t for t in amp)]
            err=max(abs(a-c) for a,c in zip(x,y))/v[0]
            if err>worst:
                worst=err
                sample=line,x,y
            projected.append(x)
        if any(abs(math.fsum(col)/4-t)>1.e-10*v[0] for col,t in zip(zip(*projected),v)):
            raise ValueError('Wrong spin average '+str(k))
    print(len(probes),'processes,',len(reference),'signed projections, largest residual',worst)
    if worst>1.e-8:
        raise ValueError('Signed and MadLoop mismatch '+str(sample))
    args.output.mkdir(exist_ok=True,parents=True)
    for name,n,rows in [('averaged',5,rates),('helicity',9,spin),('reference',9,reference)]:
        with (args.output/(name+'.csv')).open('w') as stream:
            w=csv.writer(stream,lineterminator='\n')
            w.writerow(KEY[:n]+VALUES)
            w.writerows([*k,*v] for k,v in sorted(rows.items()) if len(k)==n)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('madloop',type=Path)
    p.add_argument('signed',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--slots',nargs='+',type=int,choices=range(14),default=list(range(12)))
    merge(p.parse_args())
