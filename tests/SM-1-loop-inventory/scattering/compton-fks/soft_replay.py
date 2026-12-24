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


def vector_pairs(process,order):
    """All external poles in a real amplitude occur in every FKS sector."""
    beam,daughters = (part.split() for part in process.split(' -> '))
    if order=='QCD':
        # A gluon can be emitted from either incident gluon or by
        # either member of a pair of indistinguishable outgoing gluons.
        out = daughters.count('G')+1
        return beam.count('G')*out+out*(out-1)//2,True
    if order=='QED':
        return (sum(x in ('W+','W-') for x in beam+daughters)
                *(1+daughters.count('A'))),False
    if order=='QED QCD' and not any(x=='G' or x.startswith('W') for x in beam+daughters):
        return 0,False
    raise ValueError(f'Unsupported vector radiation order {order}')


def cases(orders,root,include_split=False):
    """Find the external massive emitters and gluon pairs on a flagged seed."""
    with orders.open() as stream:
        for row in csv.DictReader(stream,delimiter='\t'):
            fractions = [float(x) for x in row['soft_failure_fractions'].split(',')]
            if not include_split and not any(fractions):
                continue
            if 'index' not in row and 'collinear_trials' not in row:
                raise ValueError('Missing native task index')
            work = root/row['run']/row.get('index','')
            original, = [x for x in work.glob('ref*') if x.is_dir()]
            if include_split:
                source, = (original/'SubProcesses').glob('P0_*/test_ME.log')
                _,labels,counts,failed = summarize(source.read_text())
                recorded = [row_counts[0]/100 for (kind,_),row_counts in zip(labels,counts)
                            if kind=='Soft']
                if recorded!=fractions:
                    raise ValueError('Disagreement between saved native soft test and '+str(orders))
                if not failed and not any(any(x) for x in counts):
                    continue
            yield row,original,*vector_pairs(row['process'],row['order'])


def audit(original,dest,pairs,gluon,collect,follow_up):
    """Only supplement a reproduced but imperfect first control."""
    row = dict(archive=dest,status='unverified')
    try:
        for path in (dest,follow_up):
            if path is None:
                break
            if path!=dest:
                if row['status']!='review' or (not collect and not path.exists()):
                    break
                row.update(prior_archive=dest,prior_status='review',
                           prior_replay_misses=row.pop('replay_misses'),
                           prior_split_misses=row.pop('replay_split_misses'),
                           archive=path,status='unverified')
            if collect and not path.exists():
                recoil = ('Rationalized massive recoil boost.' not in
                          (original/'SubProcesses/genps_fks.f').read_text())
                if pairs:
                    proc, = (original/'SubProcesses').glob('P0_*')
                    if 'CALL EXT_V' in (proc/'matrix_1.f').read_text():
                        vector_soft.verify(original,pairs,gluon)
                        pairs = 0
                if not recoil and not pairs:
                    raise ValueError('No additional stabilization applies')
                with contextlib.redirect_stdout(sys.stderr),contextlib.suppress(vector_soft.Unresolved):
                    vector_soft.replay(original.resolve(),path.resolve(),pairs,gluon,recoil,
                                       all_gluon_pairs=gluon)
            row.update(verify(original,path))
    except (OSError,ValueError,subprocess.SubprocessError) as exc:
        row['notes'] = str(exc)
    return row


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--orders',nargs=2,type=Path,metavar=('AUDIT_TSV','RUNS'),
                     action='append',required=True)
    arg.add_argument('--archive',type=Path,required=True)
    arg.add_argument('--follow-up',type=Path,help='Separate archive for a further stability control')
    arg.add_argument('--include-split',action='store_true',
                     help='Also inspect each raw log for split-only and collinear misses')
    arg.add_argument('--run',action='store_true',help='Collect missing replays serially before auditing')
    args = arg.parse_args()
    if args.follow_up and args.follow_up.resolve()==args.archive.resolve():
        arg.error('Follow-up controls need a separate directory')
    writer = csv.DictWriter(sys.stdout,delimiter='\t',lineterminator='\n',fieldnames=[
        'process','order','source','archive','status','soft_seed','trials','raw_misses',
        'replay_misses','raw_split_misses','replay_split_misses','notes',
        'prior_archive','prior_status','prior_replay_misses','prior_split_misses'])
    writer.writeheader()
    seen = set()
    errors = 0
    for rates,root in args.orders:
        for meta,original,pairs,gluon in cases(rates,root,args.include_split):
            if original.resolve() in seen:
                raise ValueError('Duplicate native reference')
            seen.add(original.resolve())
            dest = args.archive/str(original).replace('/','_')
            follow = args.follow_up/dest.name if args.follow_up else None
            row = dict(process=meta['process'],order=meta['order'],source=original)
            row.update(audit(original,dest,pairs,gluon,args.run,follow))
            errors += row['status']!='resolved'
            writer.writerow(row)
            sys.stdout.flush()
    if errors:
        raise SystemExit(f'{errors} unresolved measured soft diagnostics')


if __name__=='__main__':
    main()
