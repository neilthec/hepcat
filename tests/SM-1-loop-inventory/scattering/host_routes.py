#!/usr/bin/env python3
"""Resolve each crossing to a public export and public host arguments.

Regenerate the out-of-order projects before asking the same reordering
functions used by run_hosts.py. No matrix element or rate is tested here.
"""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from inventory import ROOT, crossed, key, process, table

sys.path.insert(0,str(ROOT/'csource/sm_loop_hosts'))
import boson_inverse
import finite_order


def order(data,requested):
    if data['provider'] in {'boson_pair','gluon_quark'}:
        return boson_inverse.reorder(data, requested)
    return finite_order.reorder(data, requested)


def resolve(row, build, models, scratch):
    legs=crossed(row['all_incoming'].split())
    if process(legs) != row['process']:
        raise ValueError('Physical label disagrees with the incoming particles')
    out=dict(process=row['process'],all_incoming=row['all_incoming'],
             route='',export_option='',host_option='',detail='')
    status=row['initial_pair']
    if status in ('unavailable','color-control'):
        if not row['reason'] or row['host_status'] != status:
            raise ValueError('Missing reason or inconsistent control status')
        out.update(route=status,detail=row['reason'])
    elif status=='available':
        out.update(route='direct',export_option='--require-crossing')
    elif status=='different-crossing':
        if row['host_status'] != status:
            raise ValueError('Only unresolved beam orders should be reordered')
        with TemporaryDirectory(dir=scratch) as work:
            project=Path(work)/'project'
            subprocess.run([build/'hepcat-loop',models,*row['all_incoming'].split(),
                            '--spinas',project,'--list'],check=True,stdout=subprocess.DEVNULL,
                           stderr=subprocess.PIPE,timeout=180)
            if not (project/'run_hosts.py').is_file():
                raise ValueError('The generated host launcher is missing')
            data=json.loads((project/'integration.json').read_text())
        try:
            mapped=order(data,legs)
            if tuple(mapped['legs']) != legs:
                raise ValueError('The order selected different particles')
            out.update(route='runtime',host_option='--physical-order '+' '.join(legs))
        except ValueError as error:
            out.update(route='missing',detail=str(error))
    else:
        raise ValueError('Run inventory.py with --check-guard first')
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('inventory',type=Path)
    p.add_argument('--build',type=Path,required=True)
    p.add_argument('--models',type=Path,default=ROOT/'models')
    p.add_argument('--scratch',type=Path,default=ROOT/'tests/results')
    a=p.parse_args()
    a.scratch.mkdir(exist_ok=True,parents=True)
    requests=table(a.inventory)
    if len(requests)!=1751 or len({key(crossed(r['all_incoming'].split())) for r in requests})!=1751:
        raise ValueError('Expected the complete physical and control inventory')
    counts=Counter()
    writer=None
    for r in requests:
        entry=resolve(r,a.build,a.models,a.scratch)
        if writer is None:
            writer=csv.DictWriter(sys.stdout,fieldnames=entry,delimiter='\t',lineterminator='\n')
            writer.writeheader()
        writer.writerow(entry)
        counts[entry['route']]+=1
    print(dict(counts),file=sys.stderr)
    if (counts['unavailable']!=20 or counts['color-control']!=198 or
            counts['direct']+counts['runtime']!=1533):
        raise SystemExit('Missing host route or changed set of controls')


if __name__=='__main__':
    main()
