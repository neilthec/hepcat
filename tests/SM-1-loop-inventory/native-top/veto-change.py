#!/usr/bin/env python3
"""Keep Born + QCD fixed and exchange a 10 GeV veto for inclusive tagged jets."""
import argparse
import csv
import ctypes as ct
import json
import math
from pathlib import Path
import random
import runpy
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
compare = runpy.run_path(str(HERE/'compare-jets.py'))
require = compare['require']
increment = runpy.run_path(str(HERE.parent/'dressed-survey.py'))['increment']


def sample(args, project):
    q = args.flavour
    i = compare['FLAVOURS'].index(q)
    seed, angle_seed, jet_seed = 8261+i, 12871+i, 24831+i
    angles, draws = 64, 524288
    if args.refine:
        seed, angle_seed, jet_seed = 14251+i, 33981+i, 56411+i
        angles, draws = 512, 1048576
    subprocess.run([args.build/'hepcat-loop',args.models,'A','A',q,q.upper(),
                    '--spinas',project],check=True)
    subprocess.run([sys.executable,'-B',project/'run_hosts.py','--build',args.build,
                    '--spinas',args.spinas,'--models',args.models,'--build-only',
                    '--tagged-jets','--qcd-only','--roots','500','--cut','.8','--tag-pt','40',
                    '--jet-radius','.4','--radiation-fraction','.04','--jet-draws',str(draws),
                    '--jet-seed',str(jet_seed),'--seed',str(seed),'--radiation-samples','256'],check=True)
    host = project/'integration'
    data = json.loads((host/'inputs.json').read_text())
    compare['checks']['benchmark_inputs'](data)
    require(data['legs']==['A','A',q,q.upper()] and data['qcd_only'] and data['tagged_jets']
            and data['energy_GeV']==500 and data['maximum_radiated_fraction']==.04
            and data['jet_draws']==draws and data['jet_seed']==jet_seed
            and data['abs_cos_max']==.8 and data['jet_radius']==.4 and data['tag_pt_GeV']==40,
            'Unmatched measurement')
    lib = ct.CDLL((host/'provider/build/location').read_text().strip())
    f = lib.hc_coefficients
    f.argtypes = [ct.c_double,ct.POINTER(ct.c_double)]
    f.restype = ct.c_int
    # The total weight includes a constant equal to the finite jet
    # correction divided by this flux and angular normalization. Replay
    # exactly the same random sample and remove that constant for the veto.
    delta,error = increment(lib,draws,jet_seed)
    lib.hc_jet_error_pb.restype = ct.c_double
    require(error==lib.hc_jet_error_pb(), 'Different real samples')
    factor = 389379338.*.8*math.sqrt(1-(2*data['masses'][2]/500)**2)/(16*math.pi*500**2)
    rng = random.Random(angle_seed)
    events = []
    for j in range(angles):
        z = .8*((j//2+rng.random())*4/angles-1)
        v = (ct.c_double*7)()
        require(f(z,v)==0 and all(map(math.isfinite,v)) and v[0]>0 and abs(v[2]+v[4])<1.e-7*v[0],
                'Failed real or virtual coefficient check')
        events.append((factor*v[0],factor*v[6]-delta))
    def estimate(values):
        return (math.fsum(values)/len(values),
                math.sqrt(math.fsum((a-b)**2 for a,b in zip(values[::2],values[1::2])))/len(values))
    (born,be),(veto,ve) = map(estimate,zip(*events))
    return dict(flavour=q,angles=angles,seed=seed,angle_seed=angle_seed,jet_seed=jet_seed,draws=draws,
                born_pb=born,born_error_pb=be,veto_pb=veto,veto_error_pb=ve,
                change_pb=delta,change_error_pb=error,tagged_pb=veto+delta,
                tagged_error_pb=math.hypot(ve,error))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--flavour',required=True,choices=list(compare['FLAVOURS']))
    p.add_argument('--build',required=True,type=Path)
    p.add_argument('--spinas',type=Path,default=ROOT.parent/'spinas')
    p.add_argument('--models',type=Path,default=ROOT/'models')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--refine',action='store_true',help='Repeat with independent seeds and 512 angles')
    args=p.parse_args()
    with tempfile.TemporaryDirectory(prefix='hc-jet-change-') as tmp:
        row=sample(args,Path(tmp).resolve()/'project')
    with args.output.open('x',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=row,delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerow(row)
