#!/usr/bin/env python3
"""Virtual part of the public radiation reference for crossed W channels."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import random
from tempfile import TemporaryDirectory

from compare import ALL, expected_points, process, virtual


def validate(data):
    legs=tuple(data['legs'])
    if (data['provider']!='charged_boson' or data['incoming_count']!=2 or
            len(legs)!=4 or data['channel']!=''.join(legs) or data['real_gluon']):
        raise ValueError('Expected four physical external bosons and a charged pair')
    process(legs)
    card=virtual.physical.inputs()
    m={'A':0.,'W+':card['MW'],'W-':card['MW'],'Z':card['MZ'],'h':card['MH']}
    expected=[card[k] for k in 'MW MZ MH MU_R MT MB MC MS MU MD Me MM MTA'.split()]
    expected.extend((1/card['aEWM1'],virtual.GS**2/(4*math.pi),*(m[f] for f in legs)))
    model=data['model']
    given=[model[k] for k in ('mw','mz','mh','scale')]+model['fermions']
    given+=[model['alpha'],model['alpha_s'],*data['masses']]
    if (data['widths'] or data['pdf'] or len(given)!=len(expected) or
            any(not math.isclose(a,b,rel_tol=1.e-12) for a,b in zip(given,expected))):
        raise ValueError('The W scattering reference requires matching model-1 inputs and zero widths')
    return legs


def generate(data,args):
    legs=validate(data)
    if not (args.points>=4 and args.points%2==0 and math.isfinite(args.energy)
            and args.energy==data['energy_GeV'] and args.cut==data['abs_cos_max']):
        raise ValueError('Expected two samples per angular stratum and matching cuts')
    n=args.points//2
    rng=random.Random(args.seed)
    grid=[(args.energy,args.cut*(2*(j+rng.random())/n-1)) for j in range(n) for _ in range(2)]
    if len(set(grid))!=args.points:
        raise ValueError('Repeated validation angles')
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    start=Path.cwd()
    mg,ufo=args.mg.resolve(),args.ufo.resolve()
    with TemporaryDirectory(dir=out) as tmp:
        try:
            os.chdir(tmp)
            virtual.decays.prepare(mg,ufo)
            results=dict(expected_points(legs,grid,args))
        finally:
            os.chdir(start)
    columns='process field energy cosine mu born ew_single ew_finite qcd_single qcd_finite'
    with (out/'virtual.csv').open('x') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(columns.split())
        for E,z in grid:
            avg=results[E,z][ALL]
            if not (avg[0]>0 and all(map(math.isfinite,avg))):
                raise ValueError('Invalid W scattering coefficients')
            writer.writerow([''.join(legs[:2]),''.join(legs[2:]),E,z,data['model']['scale'],
                             avg[0],avg[1],avg[3],0.,0.])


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
