#!/usr/bin/env python3
"""Check signed quark transfers against all four independent MadLoop orders."""
import argparse
import csv
from itertools import product
import math
from pathlib import Path

from channels import TASKS, channels

KEY="beam field energy cosine mu h1 h2 h3 h4".split()
ORDERS=("EW6","EW4GG2","EW2GG4","GG6")
SECTORS=("ew","mixed","qcd")
VALUES="born_ew born_mixed born_gg".split()+[
    order+'_'+label for order in ORDERS for label in ('ir_re','ir_im','re','im')]
SIGNED="sector color born_ew born_gg ir_re ir_im re im".split()
SPINS=tuple(product((-1,1),repeat=4))


def read(target,path,signed):
    with path.open() as stream:
        rows=csv.reader(stream)
        if next(rows,None)!=KEY+(SIGNED if signed else VALUES):
            raise ValueError('Wrong header in '+str(path))
        for row in rows:
            spin=tuple(int(x) for x in row[5:9] if x)
            key=tuple(row[:2])+tuple(map(float,row[2:5]))+spin
            if signed:
                key+=row[9],int(row[10])
            values=tuple(map(float,row[11 if signed else 9:]))
            if (len(values)!=(6 if signed else 19) or key in target or
                    not all(map(math.isfinite,values)) or not all(map(math.isfinite,key[2:5]))):
                raise ValueError('Invalid or repeated record '+str(key))
            target[key]=values


def project(reference,key):
    born=[0.]*3
    total=[0.]*16
    for color,weight in ((1,9),(8,2)):
        e,g=reference[key+('ew',color)][:2]
        born[0]+=weight*e*e
        born[1]+=weight*2*e*g
        born[2]+=weight*g*g
        for j,sector in enumerate(SECTORS):
            tree=reference[key+(sector,color)]
            if (e,g)!=tree[:2]:
                raise ValueError('Inconsistent tree '+str(key))
            for i,amplitude in enumerate((e,g)):
                for k,component in enumerate(tree[2:]):
                    total[4*(i+j)+k]+=2*weight*amplitude*component
    return born+total


def merge(args):
    mg,ref={},{}
    requested=set()
    for slot in args.slots:
        requested.update(channels(slot))
        name='quark'+str(slot)+'.csv'
        path=args.madloop/name
        if not path.is_file():
            path=args.madloop/('work-'+str(slot))/name
        read(mg,path,False)
        read(ref,args.signed/str(slot)/'reference.csv',True)
    averages={k for k in mg if len(k)==5}
    if {k[:2] for k in averages}!=requested or len(averages)!=4*len(requested):
        raise ValueError('Missing requested reactions or kinematics')
    if len(mg)!=17*len(averages) or len(ref)!=96*len(averages):
        raise ValueError('Wrong grid size')
    worst=0.
    for k in sorted(averages):
        norm=sum(mg[k][:3])
        if norm<=0:
            raise ValueError('Invalid Born norm '+str(k))
        grid=[]
        for h in SPINS:
            x=mg[k+h]
            y=project(ref,k+h)
            for name,p,q in zip(VALUES,x,y):
                err=abs(p-q)/norm
                if err>worst:
                    worst=err
                    sample=k+h,name,p,q
            grid.append(x)
        if max(abs(math.fsum(c)/36-v) for c,v in zip(zip(*grid),mg[k]))>1.e-10*norm:
            raise ValueError('Wrong spin and color average '+str(k))
    print(len(requested),'reactions,',len(ref),'signed coefficients,')
    print(len(mg)-len(averages),'fixed spins,',len(averages),'averages, max scaled discrepancy',worst)
    if worst>1.e-8:
        raise ValueError('Signed and MadLoop mismatch '+str(sample))
    args.output.mkdir(exist_ok=True,parents=True)
    for name,n,cols,data in [('averaged',5,VALUES,mg),('helicity',9,VALUES,mg),
                             ('reference',11,SIGNED,ref)]:
        with (args.output/(name+'.csv')).open('w') as stream:
            w=csv.writer(stream,lineterminator='\n')
            w.writerow(KEY[:n]+cols)
            w.writerows([*k,*v] for k,v in sorted(data.items()) if len(k)==n)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('madloop',type=Path)
    parser.add_argument('signed',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--slots',nargs='+',type=int,choices=range(len(TASKS)),default=range(16))
    merge(parser.parse_args())
