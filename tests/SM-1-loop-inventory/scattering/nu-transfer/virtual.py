#!/usr/bin/env python3
"""Fresh massive MadLoop coefficients for an elastic fermion host survey."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'checks'))
import sm_transfer_sampling as transfer


def projects(data,ml,massive):
    n,f,g,h=data['legs']
    nu,charged=n.lower(),f.lower()
    if massive:
        eligible=nu in ('e','m','l') and (charged not in ('e','m','l') or 'eml'.index(nu)<'eml'.index(charged) or n==f)
    else:
        eligible=nu in ml.portal.BEAMS and n[1:]==nu[1:]
    if (data['provider']!='neutral_transfer' or data['incoming_count']!=2 or (g,h)!=(n,f)
            or not eligible or charged not in ml.portal.MASS or data['channel']!=n):
        raise ValueError('Expected an elastic lepton and charged fermion in physical order')
    kind=('identical' if n==f else 'partner' if nu=='n'+charged else 'lepton' if charged in 'eml' else
          'up' if charged in 'uct' else 'down')
    strong=kind in ('up','down')
    if data['real_gluon']!=strong:
        raise ValueError('Inconsistent real and virtual QCD correction')
    card=ml.physical.inputs()
    model=data['model']
    expected=[card[k] for k in 'MW MZ MH MU_R MT MB MC MS MU MD Me MM MTA'.split()]
    first=card[ml.portal.MASS[nu]] if massive else 0.
    expected.extend([1/card['aEWM1'],ml.portal.GS**2/(4*math.pi),first,card[ml.portal.MASS[charged]]])
    values=[model[k] for k in ('mw','mz','mh','scale')]+model['fermions']
    values+=[model['alpha'],model['alpha_s'],*data['masses'][:2]]
    if (data['widths'] or data['pdf'] or data['masses'][:2]!=data['masses'][2:] or
            len(expected)!=len(values) or
            any(not math.isclose(a,b,rel_tol=1.e-12) for a,b in zip(expected,values))):
        raise ValueError('The direct comparison needs the model-1 masses and couplings with zero widths')
    for order in (['QED','QCD'] if strong else ['QED']):
        signs=(n.isupper(),f.isupper()) if massive else (f.isupper(),n[0].isupper())
        index,=[i for i,p in enumerate(ml.TASKS) if p[:4]==(kind,order,*signs)]
        yield index


def generate(data,args):
    massive=data['masses'][0]>0
    if massive:
        sys.path.insert(0,str(HERE.parent/'charged-transfer'))
    import madloop as ml
    jobs=list(projects(data,ml,massive))
    if not (args.points>=4 and args.points%2==0 and math.isfinite(args.energy)
            and args.energy==data['energy_GeV'] and args.energy>sum(data['masses'][:2])
            and args.cut==data['abs_cos_max'] and 0<args.cut<1):
        raise ValueError('Expected an even count of at least four interior points in the specified survey')
    n,f,_,_=data['legs']
    count=args.points//2
    rng=random.Random(args.seed)
    ml.GRID[:]=[(args.energy,transfer.cosine(data,(i+rng.random())/count))
                for i in range(count) for _ in range(2)]
    if len(set(ml.GRID))!=args.points:
        raise ValueError('Repeated validation point')
    mg,ufo=args.mg.resolve(),args.ufo.resolve()
    output=args.output.resolve()
    output.mkdir(parents=True,exist_ok=False)
    start=Path.cwd()
    tables=[]
    with TemporaryDirectory(dir=output) as tmp:
        try:
            os.chdir(tmp)
            ml.decays.prepare(mg,ufo)
            for index in jobs:
                ml.generate(index)
                folder=ml.compile_probe(index)
                tables.append(ml.combine(index,folder,n.lower(),f.lower(),1))
        finally:
            os.chdir(start)
    with (output/'virtual.csv').open('x') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow('process field energy cosine mu born ew_single ew_finite qcd_single qcd_finite color24 color34 angle_map'.split())
        for point in ml.GRID:
            born,pole,_,finite,_=tables[0][point][()]
            qp=qf=color=0.
            if len(tables)==2:
                check,qp,_,qf,_=tables[1][point][()]
                if not math.isclose(born,check,rel_tol=1.e-10):
                    raise ValueError('EW and QCD projections have different Born terms')
                # One colored line, joining initial and final charged
                # particles. Legs 3 and 4 are not a quark pair.
                color=-4*born/3
            if not (born>0 and all(map(math.isfinite,(born,pole,finite,qp,qf)))):
                raise ValueError('Invalid MadLoop interference')
            writer.writerow([n+f,n+f,*point,data['model']['scale'],born,pole,finite,qp,qf,color,0.,transfer.NAME])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ('inputs','output','mg','ufo'):
        p.add_argument('--'+arg,type=Path,required=True)
    p.add_argument('--energy',type=float,required=True)
    p.add_argument('--cut',type=float,required=True)
    p.add_argument('--points',type=int,required=True)
    p.add_argument('--seed',type=int,required=True)
    args=p.parse_args()
    generate(json.loads(args.inputs.read_text()),args)
