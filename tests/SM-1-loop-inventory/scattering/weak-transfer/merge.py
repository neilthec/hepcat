#!/usr/bin/env python3
"""Independent spin, color and coupling-order checks for pure W transfers."""
import argparse
import csv
import math
from pathlib import Path
import sys

from beams import TASKS,group,spins,initial

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'quark-transfer'))
import merge as quarks
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'charged-transfer'))
import importlib.util
source=Path(__file__).resolve().parent.parent/'charged-transfer/merge.py'
spec=importlib.util.spec_from_file_location('lepton_projection',source)
leptons=importlib.util.module_from_spec(spec)
spec.loader.exec_module(leptons)


def compare(args,slots,color):
    if not slots:
        return
    output=args.output/('quark' if color else 'lepton')
    mg,reference,pairs={},{},{}
    for i in slots:
        path=args.madloop/('weak'+str(i)+'.csv')
        if not path.is_file():
            path=path.parent/f'work-{i}'/path.name
        signed=args.signed/str(i)/'reference.csv'
        if color:
            quarks.read(mg,path,False)
            quarks.read(reference,signed,True)
        else:
            for target,src in ((mg,path),(reference,signed)):
                projected=leptons.read(src)
                if set(target)&set(projected):
                    raise ValueError('Repeated phase-space point')
                target.update(projected)
        for legs in TASKS[i]:
            pairs[legs[:2]]=legs
    averages={k for k in mg if len(k)==5}
    if set(pairs)!={k[:2] for k in averages} or len(averages)!=4*len(pairs):
        raise ValueError('Missing physical reaction or point')
    worst=0.
    nspins=0
    for k in sorted(averages):
        legs=pairs[k[:2]]
        norm=mg[k][0]
        if norm<=0:
            raise ValueError('Nonpositive Born norm')
        rows=[]
        for h in spins(legs):
            nspins+=1
            x=mg[k+h]
            if color:
                y=quarks.project(reference,k+h)
            else:
                b,*amp=reference[k+h]
                multiplicity=3**group(legs)
                y=[multiplicity*b*b,*(2*multiplicity*b*c for c in amp)]
            for j,(a,c) in enumerate(zip(x,y)):
                error=abs(a-c)/norm
                if error>worst:
                    worst=error
                    sample=k+h,j,a,c,norm
            rows.append(x)
        divisor=initial(legs)*3**group(legs)
        if max(abs(math.fsum(c)/divisor-v) for c,v in zip(zip(*rows),mg[k]))>1.e-10*norm:
            raise ValueError('Wrong physical spin average '+str(k))
    print(output,len(pairs),'reactions,',nspins,'fixed spins,',len(averages),'averages, worst',worst)
    if len(reference)!=(6 if color else 1)*nspins or len(mg)!=nspins+len(averages):
        raise ValueError('Unexpected or missing grid entries')
    if worst>1.e-8:
        raise ValueError('Independent signed discrepancy '+str(sample))
    output.mkdir(parents=True,exist_ok=True)
    values=quarks.VALUES if color else leptons.VALUES
    for name,n,cols,rows in [('averaged',5,values,mg),('helicity',9,values,mg),
                             ('reference',11 if color else 9,quarks.SIGNED if color else values,reference)]:
        with (output/(name+'.csv')).open('w') as stream:
            w=csv.writer(stream,lineterminator='\n')
            w.writerow(quarks.KEY[:n]+cols)
            w.writerows([*k,*v] for k,v in sorted(rows.items()) if len(k)==n)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('madloop',type=Path)
    p.add_argument('signed',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--slots',type=int,choices=range(24),nargs='+',default=range(24))
    args=p.parse_args()
    compare(args,[i for i in args.slots if i<16],False)
    compare(args,[i for i in args.slots if i>=16],True)
