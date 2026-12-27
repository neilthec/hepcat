#!/usr/bin/env python3
"""Run the public HEPCAT hosts for four-boson reactions with W beams."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys

from w_channels import channels, incoming
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(HERE.parent))
from annihilation import checks


def run(args):
    legs=list(channels())[args.index]
    project=Path('project').resolve()
    subprocess.run([args.build/'hepcat-loop',ROOT/'models',*incoming(legs),
                    '--require-crossing','--spinas',project],check=True)
    expected=''.join(legs)
    data=json.loads((project/'integration.json').read_text())
    if tuple(data['legs'])!=legs or data['channel']!=expected:
        raise ValueError('Wrong W export')
    cmd=[sys.executable,'-B','-u',project/'run_hosts.py','--build',args.build,
         '--spinas',args.spinas,'--models',ROOT/'models','--madgraph',args.madgraph,
         '--calchep',args.calchep,'--roots','500','--cut','.8','--radiation-fraction','.04',
         '--seed',str(args.seed),'--points',str(args.points),'--iterations','3',
         '--radiation-samples',str(args.samples)]
    if args.angular_map != 'linear':
        cmd.extend(['--angular-map',args.angular_map])
    if args.survey_workers != 1:
        cmd.extend(['--survey-workers',str(args.survey_workers)])
    if args.spin_workers != 1:
        cmd.extend(['--spin-workers',str(args.spin_workers)])
    if args.ufo:
        cmd.extend(['--native-ufo',args.ufo,'--reference-points',str(args.angles),
                    '--reference-samples',str(args.reference_samples)])
    status=subprocess.run(cmd)
    folder=project/'integration'
    for name in ('inputs.json','rates.tsv','components.tsv','native/virtual.csv',
                 'native/points.tsv','native/integrand.csv','native/rates.tsv',
                 'native/comparison.tsv','native/real.tsv','native/sampling.json'):
        if (folder/name).is_file():
            Path(name).parent.mkdir(exist_ok=True)
            shutil.copyfile(folder/name,name)
    status.check_returncode()
    inputs=json.loads(Path('inputs.json').read_text())
    if tuple(inputs['legs'])!=legs or inputs['channel']!=expected:
        raise ValueError('Unexpected physical process')
    checks(folder,inputs)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('index',choices=range(26),type=int)
    for flag in ('build','spinas','madgraph','calchep'):
        parser.add_argument('--'+flag,type=Path,required=True)
    parser.add_argument('--ufo',type=Path,help='Also run shared-subtraction checks')
    parser.add_argument('--points',type=int,default=24)
    parser.add_argument('--samples',type=int,default=32)
    parser.add_argument('--angles',type=int,default=16)
    parser.add_argument('--reference-samples',type=int,default=1024)
    parser.add_argument('--angular-map',choices=('linear','poles'),default='linear')
    parser.add_argument('--survey-workers',type=int,choices=range(1,5),default=1,
                        help='Independent signed host surveys to run at once')
    parser.add_argument('--spin-workers',type=int,choices=range(1,82),metavar='N',default=1,
                        help='Spin projections to compute concurrently per survey')
    parser.add_argument('--seed',type=int)
    args=parser.parse_args()
    if args.seed is None:
        args.seed=23701+args.index
    run(args)
