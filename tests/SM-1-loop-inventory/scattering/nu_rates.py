#!/usr/bin/env python3
"""Nine charged lepton beams producing neutrino pairs with a photon veto."""
import argparse
import csv
import subprocess
import sys
import importlib
from pathlib import Path
import tempfile

from current_ct import final_neutrinos
from inverse import ROOT, host, report

driver=importlib.import_module('current-fks')
tasks=list(final_neutrinos())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['list','points','counterterms','native','hosts','report'])
    p.add_argument('--index',type=int,choices=range(len(tasks)))
    for field in ('mg','ufo','work','project','build','spinas','calchep','records','output','cli'):
        p.add_argument('--'+field,type=Path)
    p.add_argument('--points',type=int)
    p.add_argument('--grid',type=int,default=2048)
    p.add_argument('--iterations',type=int,default=4)
    p.add_argument('--exponent',type=int,default=13,choices=(12,13,14))
    p.add_argument('--seed',type=int)
    p.set_defaults(map_cut=True)
    p.add_argument('--require-complete',action='store_true')
    args=p.parse_args()
    requests=[driver.Request(i,t) for i,t in enumerate(tasks)]
    if args.mode=='list':
        for q in requests:
            print(q.index,q.name,q.command,sep='\t')
        return
    needs={'native':('index','work','mg','ufo'),
           'hosts':('index','project','records','mg','build','calchep','spinas'),
           'report':('work','records','output'),'counterterms':('records',),'points':('records','build')}
    for key in needs[args.mode]:
        if getattr(args,key) is None:
            p.error('Supply --'+key)
    if args.mode=='points':
        run=subprocess.run([args.build/'test_sm_pair_exchange',ROOT/'models',
                            args.records,'--neutrino-final'],
                           stdout=subprocess.PIPE,text=True,check=True)
        lines=run.stdout.splitlines()
        header='process\tstatus\tmax_scaled_error\tfixed_spin_count\taverage_count'
        rows=list(csv.DictReader(lines[lines.index(header):],delimiter='\t'))
        if len(rows)!=9 or {r['process'] for r in rows}!={q.name for q in requests}:
            raise ValueError('Incomplete charged beam scan')
        writer=csv.DictWriter(sys.stdout,fieldnames=header.split(),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    elif args.mode=='report':
        args.hosts=[args.records]
        report.run(args,requests)
    elif args.mode=='counterterms':
        check=importlib.import_module('current-check').check
        with tempfile.TemporaryDirectory() as work:
            error=max(check(Path(work),t,first,args.records) for t in tasks for first in (3,4))
            print("72 local checks, maximum residual / Born",error)
    else:
        if args.seed is None:
            args.seed=(38170 if args.mode=='native' else 28070)+args.index
        if args.points is None:
            args.points=32768 if args.mode=='native' else 128
        if min(args.seed,args.points,args.grid,args.iterations)<1:
            p.error('Use positive settings')
        if args.mode=='native':
            driver.run(args,task=tasks[args.index])
        else:
            host(args,requests[args.index])

if __name__=='__main__':
    main()
