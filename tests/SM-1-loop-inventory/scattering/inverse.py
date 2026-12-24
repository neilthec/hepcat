#!/usr/bin/env python3
"""Independent MadFKS and both HEPCAT hosts for inverse fermion pairs."""
import argparse
import csv
import importlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent/'native-neutral'))
import massive
import report
import four_quarks
from current_ct import negative_currents, quark_currents


def cases():
    for _, a, b in massive.inclusive.cases():
        if a in massive.LEPTON and b in massive.LEPTON:
            yield 'massive', ((b,b.upper(),a,a.upper()), 'inclusive', 'QED')
    for kind, a, b in four_quarks.channels():
        if kind in ('neutral', 'partners'):
            yield 'quarks', (kind,b,a)
    for task in four_quarks.conjugates():
        yield 'quarks', task
    for task in negative_currents():
        yield 'current', task
    for task in quark_currents():
        yield 'current', task


TASKS = list(cases())


def request(i):
    mode, task = TASKS[i]
    if mode=='current':
        return importlib.import_module('current-fks').Request(i,task)
    return report.Request(mode,i,task=task)


def host(args, req):
    a,b,c,d = req.legs
    def anti(x):
        return x.capitalize() if x.islower() else x.lower()
    incoming = [a,b,anti(c),anti(d)]
    project = args.project
    exe = args.cli or args.build / 'hepcat-loop'
    subprocess.run([exe, ROOT/'models', *incoming,'--require-crossing','--spinas',project],
                   check=True)
    data = json.loads((project/'integration.json').read_text())
    if req.mode=='current':
        provider=req.kind+('_pair' if req.kind=='exchange' else '_current')
    else:
        provider='quark_pair' if req.mode=='quarks' else 'pair_closed'
    channel = anti(b) if provider=='leptonic_current' else a
    if data['legs']!=list(req.legs) or data['channel']!=channel or data['provider']!=provider:
        raise ValueError('Wrong provider or crossing')
    with (project/'process.tsv').open() as f:
        rows = list(csv.DictReader(f,delimiter='\t'))
    if not rows or any(r['canonical_all_incoming'].split()!=incoming for r in rows):
        raise ValueError('Wrong formula')
    options=[]
    if getattr(args,'map_cut',False):
        if req.cut!='veto':
            raise ValueError('The angular map requires an angular cut')
        options.append('--map-cut')
    subprocess.run([sys.executable,'-B',project/'run_hosts.py','--build',args.build,
                    '--models',ROOT/'models','--spinas',args.spinas,'--calchep',args.calchep,
                    '--madgraph',args.mg,'--points',str(args.points),
                    '--iterations',str(args.iterations),'--seed',str(args.seed),*options], check=True)
    path = args.records / str(req.index)
    path.mkdir(parents=True,exist_ok=False)
    names = ['rates.tsv','inputs.json']
    if req.mode=='quarks':
        names.append('components.tsv')
    for name in names:
        shutil.copy2(project/'integration'/name,path/name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['list','native','hosts','report','counterterms'])
    p.add_argument('--index',type=int,choices=range(len(TASKS)))
    for name in ('mg','ufo','work','project','build','spinas','calchep','records','output','cli'):
        p.add_argument('--'+name,type=Path)
    p.add_argument('--points',type=int)
    p.add_argument('--grid',type=int,default=2048)
    p.add_argument('--iterations',type=int,default=4)
    p.add_argument('--seed',type=int)
    p.add_argument('--map-cut',action='store_true',help='Request sampling only the accepted angular interval')
    p.add_argument('--exponent',type=int,default=13,choices=(12,13,14))
    p.add_argument('--require-complete',action='store_true')
    args=p.parse_args()
    requests = list(map(request,range(len(TASKS))))
    if len(requests)!=66 or len({q.name for q in requests})!=48:
        raise ValueError('Expected 48 distinct inverse channels and 66 native orders')
    if args.mode=='list':
        for q in requests:
            print(q.index,q.name,q.command,sep='\t')
        return
    if args.mode=='counterterms':
        if args.records is None:
            p.error('--records must give the inverse MadLoop charged-lepton tables')
        ew = importlib.import_module('inclusive-check')
        quarks = importlib.import_module('four-check')
        charged = importlib.import_module('current-check')
        with tempfile.TemporaryDirectory() as work:
            errors = []
            for q in requests:
                if q.mode=='massive':
                    value = ew.check(Path(work), q.legs[0], q.legs[2], args.records)
                elif q.mode=='current':
                    value = max(charged.check(Path(work), TASKS[q.index][1], first,
                                              args.records.parent/(q.kind+'-current-madloop'))
                                for first in (3,4))
                else:
                    value = quarks.check(Path(work), q.group, q.a, q.b)
                errors.append(value)
            print('12 charged-lepton, 63 quark and 336 current checks. Maximum residual / Born',max(errors))
        return
    needs = {'native':('index','work','mg','ufo'),
             'hosts':('index','project','records','mg','build','calchep','spinas'),
             'report':('work','records','output')}
    for key in needs[args.mode]:
        if getattr(args,key) is None:
            p.error('Supply --'+key)
    if args.mode=='report':
        args.hosts=[args.records]
        report.run(args,requests)
        return
    mode,task=TASKS[args.index]
    if args.mode=='hosts' and mode=='current' and not requests[args.index].keep_born:
        p.error('The preceding index generates both host orders in one run')
    if args.seed is None:
        args.seed = (53281 if args.mode=='native' else 2123)+args.index
    if args.points is None:
        args.points=32768 if args.mode=='native' else 128
    if min(args.seed,args.points,args.grid,args.iterations)<1:
        p.error('Use positive settings')
    if args.mode=='native':
        driver = (massive if mode=='massive' else
                  importlib.import_module('four-fks' if mode=='quarks' else 'current-fks'))
        driver.run(args,task=task)
    else:
        host(args,requests[args.index])


if __name__=='__main__':
    main()
