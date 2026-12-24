#!/usr/bin/env python3
"""Fresh physical MadLoop grid for charged doublet exchange."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory

from beams import TASKS,group,process
import madloop as ml

sys.path.insert(0,str(ml.CHECKS))
import sm_transfer_sampling as transfer


def project(data):
    legs=tuple(data['legs'])
    matches=[i for i,states in enumerate(TASKS) if legs in states]
    if (len(matches)!=1 or data['provider']!='weak_transfer' or data['incoming_count']!=2
            or data['channel']!=legs[0] or data['real_gluon']!=(group(legs)>0)):
        raise ValueError('Expected physical W transfer between distinct weak doublets')
    card=ml.physical.inputs()
    model=data['model']
    expected=[card[k] for k in 'MW MZ MH MU_R MT MB MC MS MU MD Me MM MTA'.split()]
    expected.extend([1/card['aEWM1'],ml.qp.GS**2/(4*math.pi)])
    expected.extend(0. if q[0].lower()=='n' else card[ml.qp.MASS[q.lower()]] for q in legs)
    values=[model[k] for k in ('mw','mz','mh','scale')]+model['fermions']
    values+=[model['alpha'],model['alpha_s'],*data['masses']]
    if (data['widths'] or data['pdf'] or len(values)!=len(expected)
            or any(not math.isclose(a,b,rel_tol=1.e-12) for a,b in zip(expected,values))):
        raise ValueError('The W transfer reference requires matching model-1 inputs and zero widths')
    return matches[0],legs


def generate(data,args):
    index,legs=project(data)
    if not (args.points>=4 and args.points%2==0 and math.isfinite(args.energy)
            and args.energy==data['energy_GeV'] and args.cut==data['abs_cos_max']):
        raise ValueError('Expected two samples per angular stratum and matching cuts')
    count=args.points//2
    rng=random.Random(args.seed)
    ml.GRID[:]=[(args.energy,transfer.cosine(data,(i+rng.random())/count))
                for i in range(count) for _ in range(2)]
    if len(set(ml.GRID))!=args.points:
        raise ValueError('Repeated validation point')
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    mg,ufo=args.mg.resolve(),args.ufo.resolve()
    start=Path.cwd()
    with TemporaryDirectory(dir=out) as tmp:
        try:
            os.chdir(tmp)
            ml.decays.prepare(mg,ufo)
            ml.generate(index)
            folder=ml.compile_probe(index)
            results=list(ml.combine(index,folder,legs,1,all_orders=True))
        finally:
            os.chdir(start)
    columns='process field energy cosine mu born ew_single ew_finite qcd_single qcd_finite'
    with (out/'virtual.csv').open('x') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow((columns+' color12 color13 color14 color23 color24 color34 angle_map').split())
        for (E,z),rows in results:
            avg=rows[()]
            born=avg[0]
            if not (born>0 and all(map(math.isfinite,avg))):
                raise ValueError('Invalid W transfer coefficients')
            # Born exchange is a color singlet on each quark line.
            c13=-4*born/3 if group(legs)==2 else 0.
            c24=-4*born/3 if group(legs)>0 else 0.
            writer.writerow([''.join(legs[:2]),''.join(legs[2:]),E,z,data['model']['scale'],
                             born,avg[3],avg[5],avg[7],avg[9],0.,c13,0.,0.,c24,0.,transfer.NAME])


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
