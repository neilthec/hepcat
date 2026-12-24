#!/usr/bin/env python3
"""Repeat both finite virtual host surveys independently and retain the primary run."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

from audit import (ENERGY, LIMIT, calchep_common_pb, check_inputs, compare, pull,
                   require, rows, verify_grid)


def validate(folder, initial, grid):
    legs = json.loads((initial/'inputs.json').read_text())['legs']
    name = ' '.join(legs[:2])+' -> '+' '.join(legs[2:])
    original = check_inputs(initial, legs)
    repeat = check_inputs(folder, legs)
    compare.same_inputs(compare.physical(original),compare.physical(repeat))
    require(original['weight']=='Born + 2 Re(Born* virtual)' and
            repeat['points']*repeat['iterations'] > original['points']*original['iterations'],
            'Expected a higher-statistics finite virtual survey')
    seeds = {original['seed'],repeat['seed']}
    require(len(seeds)==2 and abs(original['seed']-repeat['seed'])!=15040,
            'Repeated host seed or component stream')
    raw = rows(grid)
    old = rows(initial/('host.tsv' if (initial/'host.tsv').exists() else 'finite.tsv'))
    verify_grid(raw)
    verify_grid(old)
    for a,b in zip(old,raw):
        if 'process' in b:
            require(b['process'] in (' '.join(legs),''.join(legs)), 'Wrong reference label')
        require(math.isclose(float(a['square']),float(b['square']),rel_tol=1.e-7),
                'Unmatched point in original reference')
    def momentum(x,y):
        return math.sqrt((ENERGY**2-(x+y)**2)*(ENERGY**2-(x-y)**2))
    a,b,c,d = original['masses']
    jac = 389379338.*momentum(c,d)/(32*math.pi*ENERGY**2*momentum(a,b))
    coarse,fine = [jac*math.fsum(float(r['weight'])*float(r['square']) for r in raw
                                 if r['order']==n) for n in ('8','16')]
    hosts = ('n_calchep','MadEvent')
    old_rates = compare.rates(initial,name,'pb',hosts,signed=True)
    fresh = compare.rates(folder,name,'pb',hosts,signed=True)
    result = dict(process=name,status='',initial=initial,repeat=folder,reference=grid,
                  initial_seed=original['seed'],repeat_seed=repeat['seed'],
                  madloop_8_pb=coarse,madloop_16_pb=fine)
    flags = set()
    for key,host in zip(('ch','me'),hosts):
        require(fresh[host][2] > old_rates[host][2], 'No increase in sample count')
        for prefix,r in (('initial_'+key,old_rates[host]),(key,fresh[host])):
            require(r[1]>0, 'Nonpositive error')
            result[prefix+'_pb'],result[prefix+'_error_pb'],result[prefix+'_calls'] = r
            adjusted = calchep_common_pb(r) if key=='ch' else r
            result[prefix+'_pull'] = pull(adjusted,(fine,0.))
        if abs(result[key+'_pull']) > 4:
            flags.add('RATE_REVIEW')
        if abs(fine-coarse) >= fresh[host][1]:
            flags.add('GRID_REVIEW')
    result['status'] = ','.join(sorted(flags)) if flags else 'REPEAT_AGREES'
    return result


def run(args):
    data = json.loads((args.initial/'inputs.json').read_text())
    mapping = data.get('finite_order')
    source = mapping['source'] if mapping else data['legs']
    project = Path('project').resolve()
    subprocess.run([args.build/'hepcat-loop',args.models,*source,'--spinas',project],check=True)
    cmd = [sys.executable,'-B','-u',project/'run_hosts.py','--build',args.build,
           '--models',args.models,'--spinas',args.spinas,'--madgraph',args.madgraph,
           '--calchep',args.calchep,'--roots',str(ENERGY),'--cut',str(LIMIT),
           '--seed',str(args.seed),'--points',str(args.points),'--iterations',str(args.iterations)]
    if mapping:
        cmd.extend(['--physical-order',*data['legs']])
    print('Running',' '.join(map(str,cmd)),flush=True)
    subprocess.run(cmd,check=True)
    return project/'integration'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--initial',type=Path,required=True)
    p.add_argument('--grid',type=Path,required=True)
    p.add_argument('--inspect',type=Path,help='Read an existing repeat instead of running')
    p.add_argument('--output',type=Path,default=Path('repeat.tsv'))
    for name in ('build','models','spinas','madgraph','calchep'):
        p.add_argument('--'+name,type=Path)
    for name in ('seed','points','iterations'):
        p.add_argument('--'+name,type=int)
    args=p.parse_args()
    if not args.inspect and not all((args.build,args.models,args.spinas,args.madgraph,
                                     args.calchep,args.seed,args.points,args.iterations)):
        p.error('Specify build, model and host paths, seed, points and iterations')
    if not args.inspect and any(Path.cwd().iterdir()):
        p.error('Use a fresh empty scratch directory')
    result=validate(args.inspect or run(args),args.initial,args.grid)
    with args.output.open('w') as fp:
        out=csv.DictWriter(fp,fieldnames=list(result),delimiter='\t',lineterminator='\n')
        out.writeheader()
        out.writerow(result)
    print(result['process'],result['status'])
    if result['status']!='REPEAT_AGREES':
        raise SystemExit(1)


if __name__=='__main__':
    main()
