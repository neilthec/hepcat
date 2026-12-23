#!/usr/bin/env python3
"""Replay or summarize the paired jet surveys at the three mass scales."""
import argparse
import csv
import json
from math import isfinite, log, pi, sqrt
from pathlib import Path
from statistics import mean, stdev
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def table(name):
    with (ROOT/name).open() as src:
        return list(csv.DictReader(src, delimiter='\t'))


def key(row):
    return (row['process'], *(int(row[k]) for k in ('points','seed','angle_seed','jet_seed','draws')))


def cases():
    archive = {key(r):r for r in table('jet-orders.tsv')}
    for mu in (500,250,1000):
        for q in 'uds':
            yield mu, archive[f'h h -> {q} {q.upper()}',128,19051,76263,311564,1048576]
        for i in range(8):
            yield mu, archive['A h -> u U',128,21111+i,77531+i,520164+i,1048576]
    for first,q in [('h',q) for q in 'cbt']+[('A',q) for q in 'dscbt']:
        seeds = (128,19051,76263,311564,1048576) if q in 'ds' else (64,9351,63971,161322,262144)
        yield 500, archive[(f'{first} h -> {q} {q.upper()}',*seeds)]


def validate(rows):
    tasks = list(cases())
    if len(rows)!=len(tasks):
        raise ValueError('Incomplete scale scan')
    cols = list(tasks[0][1])[2:13]
    running = {float(row['scale_GeV']):row for row in table('yukawa-inputs/crundec.tsv')}
    masses = dict(u=.00216,d=.00470,s=.095,c=1.3,b=4.2,t=172.5)
    worst = dict(ew=0.,born=0.,qcd=0.,hard_error=0.)
    for r,(mu,old) in zip(rows,tasks):
        if key(r)!=key(old) or float(r['yukawa_scale_GeV'])!=mu:
            raise ValueError('Inconsistent measurement or seeds')
        for col in cols:
            r[col]=float(r[col])
            if not isfinite(r[col]) or ('error' in col and r[col]<0):
                raise ValueError('Invalid integral')
        b=float(old['born_pb'])
        if r['born_pb']<=0 or r['shared_error_pb']<=0:
            raise ValueError('Missing Born or hard integration')
        if max(abs(r['born_pb']+r['qcd_change_pb']-r['born_qcd_pb']),
               abs(r['born_qcd_pb']+r['ew_change_pb']-r['sum_pb']))>1.e-11*b:
            raise ValueError('Inconsistent sum')
        # Same sampling in both schemes. The entire EW difference must cancel.
        worst['ew']=max(worst['ew'],abs(r['ew_change_pb']-float(old['ew_change_pb']))/b)
        if r['process'].startswith('A '):
            # Single scalar end, any kinematics. Test the new gluon tree,
            # the subtracted integral and the virtual insertion together.
            q=r['process'].split()[3]
            ratio=float(running[mu][q+'_GeV'])/masses[q]
            delta=1.117**2/(4*pi*pi)*(4/3+2*log(mu/masses[q]))
            for name,col in [('born','born_pb'),('qcd','qcd_change_pb'),('hard_error','shared_error_pb')]:
                expected=float(old[col])+(2*delta*b if name=='qcd' else 0.)
                worst[name]=max(worst[name],abs(r[col]-ratio**2*expected)/b)
    print('Largest paired differences in original Born units', worst)
    if max(worst.values())>2.e-8:
        raise ValueError('Inconsistent running Yukawa or radiation')
    for mu in (250,500,1000):
        for proc in ('h h -> u U','h h -> d D','h h -> s S','A h -> u U'):
            subset=[r for r in rows if r['process']==proc and float(r['yukawa_scale_GeV'])==mu]
            def avg(col):
                return mean(r[col+'_pb'] for r in subset)
            n=len(subset)
            err=stdev(r['sum_pb'] for r in subset)/sqrt(n) if n>1 else avg('sum_error')
            b=avg('born')
            print(mu,proc,'B, QCD/B, EW/B, total/B, pb, error in pb',
                  *(f'{v:.6g}' for v in (b,avg('qcd_change')/b,avg('ew_change')/b,avg('sum')/b,avg('sum'),err)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group()
    group.add_argument('--collect',type=Path,help='Directory with numbered JSON reports. Write a new TSV on stdout')
    group.add_argument('--run',type=int,choices=range(41),metavar='INDEX',help='Run one case (0 to 40), passing build and output options after --')
    p.add_argument('options',nargs=argparse.REMAINDER)
    args=p.parse_args()
    if args.run is not None:
        mu,row=list(cases())[args.run]
        proc,n,seed,angular,jet,draws=key(row)
        a,b,_,q,_=proc.split()
        subprocess.run([sys.executable,'-B',ROOT/'jet-orders.py','--beam',a,b,'--quark',q,
                        '--angles',str(n),'--seed',str(seed),'--angle-seed',str(angular),
                        '--jet-seed',str(jet),'--draws',str(draws),'--yukawa-scale',str(mu),
                        *(args.options[1:] if args.options[:1]==['--'] else args.options)],check=True)
    elif args.collect:
        from contextlib import redirect_stdout
        rows=[json.loads((args.collect/f'{i}.json').read_text()) for i,_ in enumerate(cases())]
        with redirect_stdout(sys.stderr):
            validate(rows)
        writer=csv.DictWriter(sys.stdout,[*next(cases())[1],'yukawa_scale_GeV'],delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    else:
        validate(table('yukawa-orders.tsv'))
