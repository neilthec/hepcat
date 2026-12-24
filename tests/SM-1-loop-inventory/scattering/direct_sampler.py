"""Run independent MadLoop at the physical energies and cuts of a host survey."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'checks'))
import sm_transfer_sampling as transfer


def model(data,ml):
    card=ml.physical.inputs()
    params=data['model']
    expected=[card[k] for k in 'MW MZ MH MU_R MT MB MC MS MU MD Me MM MTA'.split()]
    expected.extend([1/card['aEWM1'],ml.GS**2/(4*math.pi)])
    mass={'G':0.,'A':0.,'Z':card['MZ'],'h':card['MH'],'W+':card['MW'],'W-':card['MW']}
    for nu in ('ne','nm','nl'):
        mass[nu]=mass[nu.capitalize()]=0.
    expected.extend(mass[f] if f in mass else card[ml.MASS[f.lower()]] for f in data['legs'])
    values=[params[k] for k in ('mw','mz','mh','scale')]+params['fermions']
    values+=[params['alpha'],params['alpha_s'],*data['masses']]
    if (data['incoming_count']!=2 or data['widths'] or data['pdf'] or len(values)!=len(expected)
            or any(not math.isclose(a,b,rel_tol=1.e-12) for a,b in zip(expected,values))):
        raise ValueError('This direct MadLoop check needs the model-1 inputs with zero widths')


def run(ml,project,survey,*,inverse_pole=True,gluon_beam=False):
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ('inputs','output','mg','ufo'):
        parser.add_argument('--'+arg,type=Path,required=True)
    parser.add_argument('--energy',type=float,required=True)
    parser.add_argument('--cut',type=float,required=True)
    parser.add_argument('--points',type=int,required=True)
    parser.add_argument('--seed',type=int,required=True)
    args=parser.parse_args()
    data=json.loads(args.inputs.read_text())
    index=project(data)
    model(data,ml)
    if not (args.points>=4 and args.points%2==0 and math.isfinite(args.energy)
            and args.energy==data['energy_GeV'] and args.cut==data['abs_cos_max']
            and 0<args.cut<1 and args.energy>max(sum(data['masses'][:2]),sum(data['masses'][2:]))):
        raise ValueError('Expected two samples per angular stratum and matching inputs')
    count=args.points//2
    rng=random.Random(args.seed)
    def angle(x):
        return transfer.cosine(data,x) if inverse_pole else args.cut*(2*x-1)
    grid=[(args.energy,angle((i+rng.random())/count)) for i in range(count) for _ in range(2)]
    if len(set(grid))!=args.points:
        raise ValueError('Repeated validation point')
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    mg,ufo=args.mg.resolve(),args.ufo.resolve()
    start=Path.cwd()
    with TemporaryDirectory(dir=out) as tmp:
        try:
            os.chdir(tmp)
            ml.decays.prepare(mg,ufo)
            values=list(survey(index,*data['legs'][:2],grid))
        finally:
            os.chdir(start)
    if len(values)!=len(grid):
        raise ValueError('Missing MadLoop points')
    with (out/'virtual.csv').open('x') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        header='process field energy cosine mu born ew_single ew_finite qcd_single qcd_finite'
        if gluon_beam:
            header+=' qcd_double'
        writer.writerow((header+' color12 color13 color14 color23 color24 color34 angle_map').split())
        for point,coefficients in zip(grid,values):
            if len(coefficients)!=11+int(gluon_beam) or coefficients[0]<=0 or not all(map(math.isfinite,coefficients)):
                raise ValueError('Invalid MadLoop projection')
            writer.writerow([''.join(data['legs'][:2]),''.join(data['legs'][2:]),*point,
                             data['model']['scale'],*coefficients,transfer.NAME if inverse_pole else ''])
