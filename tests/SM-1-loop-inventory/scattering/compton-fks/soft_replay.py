#!/usr/bin/env python3
"""Replay flagged native soft checks and audit them separately from integrated rates."""
import argparse
import contextlib
import csv
from pathlib import Path
import re
import subprocess
import sys

import vector_soft


def summarize(text):
    seed, = re.findall(r'with seed\s+(\d+)',text)
    failures = [tuple(map(int,r.split())) for r in re.findall(r'Failures:([^\n]+)',text)]
    ids = re.findall(r'Sum of all orders:\s+(Soft|Collinear) test\s+(\d+) (PASSED|FAILED)\.',text)
    if not ids or len(ids)!=len(failures) or any(not r or min(r)<0 or max(r)>100 for r in failures):
        raise ValueError('Incomplete sector diagnostics')
    labels = [(kind,int(i)) for kind,i,_ in ids]
    if len(set(labels))!=len(labels) or not any(kind=='Soft' for kind,_ in labels):
        raise ValueError('Missing or repeated sector')
    return seed,labels,failures,'FAILED.' in text


def verify(original,dest):
    if (original/'test_ME_input.txt').read_text().split()[:6]!=['2','-2','-2','100','100','0']:
        raise ValueError('Not a native 100-trial control')
    source, = (original/'SubProcesses').glob('P0_*/test_ME.log')
    initial = summarize(source.read_text())
    base = summarize((dest/'baseline.log').read_text())
    if initial!=base:
        raise ValueError('The original soft test did not reproduce')
    seed,ids,old,_ = initial
    corrected,stages,new,failed = summarize((dest/'stable.log').read_text())
    if (seed,ids,list(map(len,old)))!=(corrected,stages,list(map(len,new))):
        raise ValueError('Changed seed, sectors or split-order count')
    fields = dict(soft_seed=seed,trials=100*len(ids),
                  raw_misses=sum(r[0] for r in old),
                  replay_misses=sum(r[0] for r in new),
                  raw_split_misses=sum(sum(r[1:]) for r in old),
                  replay_split_misses=sum(sum(r[1:]) for r in new))
    fields['status'] = 'review' if failed or any(any(r) for r in new) else 'resolved'
    return fields


def cases(orders,root):
    """Find the external massive emitters and gluon pairs on a flagged seed."""
    with orders.open() as stream:
        for row in csv.DictReader(stream,delimiter='\t'):
            fractions = [float(x) for x in row['soft_failure_fractions'].split(',')]
            if not any(fractions):
                continue
            work = root/row['run']/row['index']
            original, = [x for x in work.glob('ref*') if x.is_dir()]
            beam,daughters = row['process'].split(' -> ')
            emitter = 'G' if row['order']=='QCD' else 'W'
            initial = sum(x.startswith(emitter) for x in beam.split())
            pairs = 0
            if initial and any(fractions[:initial]):
                pairs = initial+sum(x.startswith(emitter) for x in daughters.split())
            yield row,original,pairs,emitter=='G'


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--orders',nargs=2,type=Path,metavar=('AUDIT_TSV','RUNS'),
                     action='append',required=True)
    arg.add_argument('--archive',type=Path,required=True)
    arg.add_argument('--run',action='store_true',help='Collect missing replays serially before auditing')
    args = arg.parse_args()
    writer = csv.DictWriter(sys.stdout,delimiter='\t',lineterminator='\n',fieldnames=[
        'process','order','source','archive','status','soft_seed','trials','raw_misses',
        'replay_misses','raw_split_misses','replay_split_misses','notes'])
    writer.writeheader()
    seen = set()
    errors = 0
    for rates,root in args.orders:
        for meta,original,pairs,gluon in cases(rates,root):
            if original.resolve() in seen:
                raise ValueError('Duplicate native reference')
            seen.add(original.resolve())
            dest = args.archive/str(original).replace('/','_')
            row = dict(process=meta['process'],order=meta['order'],source=original,
                       archive=dest,status='unverified')
            try:
                if args.run and not dest.exists():
                    # Preserve all original calculations and failed diagnostics.
                    recoil = ('Rationalized massive recoil boost.' not in
                              (original/'SubProcesses/genps_fks.f').read_text())
                    if not recoil and not pairs:
                        raise ValueError('No additional stabilization applies')
                    with contextlib.redirect_stdout(sys.stderr):
                        vector_soft.replay(original.resolve(),dest.resolve(),pairs,gluon,recoil,
                                           all_gluon_pairs=gluon)
                row.update(verify(original,dest))
            except (OSError,ValueError,subprocess.SubprocessError) as exc:
                row['notes'] = str(exc)
            errors += row['status']!='resolved'
            writer.writerow(row)
            sys.stdout.flush()
    if errors:
        raise SystemExit(f'{errors} unresolved measured soft diagnostics')


if __name__=='__main__':
    main()
