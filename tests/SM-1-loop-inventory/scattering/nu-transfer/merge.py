#!/usr/bin/env python3
"""Combine independent QED and QCD virtual insertions at the transfer grid."""
import argparse
import csv
from pathlib import Path
from itertools import product
import math

KEY='beam field energy cosine mu h1 h2 h3 h4'.split()
VALUES='born ir_re ir_im re im'.split()


def read(path):
    rows={}
    with path.open() as stream:
        reader=csv.reader(stream)
        if next(reader)!=KEY+VALUES:
            raise ValueError('Unexpected table '+str(path))
        for row in reader:
            key=tuple(row[:2])+tuple(map(float,row[2:5]))+tuple(int(x) for x in row[5:9] if x)
            values=tuple(map(float,row[9:]))
            if (len(key) not in (5,9) or len(values)!=5 or key in rows or
                    not all(map(math.isfinite,values))):
                raise ValueError('Repeated or invalid point '+str(key))
            rows[key]=values
    return rows


def merge(args):
    spin={}
    strong=set()
    for index in (range(20,24) if args.partners else range(4 if args.leptons else 20)):
        name='transfer'+str(index)+'.csv'
        path=args.folder/name
        if not path.exists():
            path=args.folder/f'work-{index}'/name
        rows=read(path)
        if len(rows)!=(60 if args.partners else 120 if index<4 else 180):
            raise ValueError('Incomplete scan '+str(path))
        for key,v in rows.items():
            if args.partners or index<12:
                if key in spin:
                    raise ValueError('Repeated EW process '+str(key))
                spin[key]=v
            else:
                if key in strong or key[1].lower() not in 'udcsbt':
                    raise ValueError('Wrong QCD process '+str(key))
                strong.add(key)
                born,*ew=spin[key]
                if abs(born-v[0])>1.e-11*spin[key[:5]][0]:
                    raise ValueError('Different QCD Born term '+str(key))
                spin[key]=(born,*(a+b for a,b in zip(ew,v[1:])))
    rates={k:v for k,v in spin.items() if len(k)==5}
    if strong!={key for key in spin if key[1].lower() in 'udcsbt'}:
        raise ValueError('Missing QCD process')
    charges='eml' if args.leptons else 'emludcsbt'
    probes={(n+l,f) for n,l,f in product('nN','eml',charges+charges.upper())
            if (f.lower()==l)==args.partners}
    if len(rates)!=4*len(probes) or {(k[0],k[1]) for k in rates}!=probes:
        raise ValueError('Wrong averaged grid')
    worst=0.
    for k,v in rates.items():
        n,f,*kin=k
        h=-1 if n.islower() else 1
        mean=[0.]*len(v)
        for i,j in product((-1,1),repeat=2):
            sample=spin[(n,f,*kin,h,i,h,j)]
            cp=spin[(n[0].swapcase()+n[1],f.swapcase(),*kin,-h,-i,-h,-j)]
            worst=max(worst,max(abs(a-b) for a,b in zip(sample,cp))/v[0])
            mean=[a+b/2 for a,b in zip(mean,sample)]
        if max(abs(a-b) for a,b in zip(mean,v))>1.e-10*v[0]:
            raise ValueError('Wrong incident spin average '+str(k))
    print(len(rates),'physical spin averages. Maximum CP residual',worst)
    if worst>1.e-8:
        raise ValueError('CP residual')
    if args.signed:
        ref=read(args.signed)
        expected={k for k in spin if len(k)==9 and k[0].islower()}
        if ref.keys()!=expected:
            raise ValueError('Missing signed rows')
        worst=0.
        for k,(born,*amp) in ref.items():
            v=spin[k]
            values=[born*born,*(2*born*a for a in amp)]
            err=max(abs(a-b) for a,b in zip(values,v))/rates[k[:5]][0]
            if err>worst:
                worst=err
                point=k,v,values
        print(len(ref),'signed Feynman projections. Maximum residual',worst)
        if worst>1.e-8:
            raise ValueError('MadLoop residual '+str(point))
    args.output.mkdir(exist_ok=True,parents=True)
    for name,n in [('averaged',5),('helicity',9)]:
        with (args.output/(name+'.csv')).open('w') as stream:
            writer=csv.writer(stream,lineterminator='\n')
            writer.writerow(KEY[:n]+VALUES)
            for k,v in sorted(spin.items()):
                if len(k)==n:
                    writer.writerow([*k,*v])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--signed',type=Path)
    parser.add_argument('--leptons',action='store_true')
    parser.add_argument('--partners',action='store_true')
    merge(parser.parse_args())
