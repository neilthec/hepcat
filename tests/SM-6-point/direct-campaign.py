#!/usr/bin/env python3
"""Run the fixed-input sewing experiment, retaining the exact candidate for every audit.

Install a native runner as WORK/native, its checkout as WORK/checkout and the
restricted model directory as WORK/seeds. Supply manifest.tsv from
inventory.py. A new campaign fixes the full input hash before the first job.
Run 'init', then 'work --phase probe' and 'work --phase audit' for each shard.
A signed screen can find a counterexample quickly. Every frozen expression,
including one that failed its screen, is eligible for full validation.
"""
import argparse
from collections import Counter, defaultdict, deque
import csv
import json
import os
from pathlib import Path
import signal
import socket
import subprocess
import tempfile
import time

from campaign import dump, file_digest, inventory, locked, model_inputs, native_pass, read

POINTS = 100000
STAGES = ('freeze', 'screen', 'audit')
LIMIT = {'freeze': 3600, 'screen': 3600, 'audit': 20*3600}


def order(manifest):
    # Finish small helicity families early in each sector while interleaving sectors.
    families = defaultdict(deque)
    for (sector, family), members in inventory(manifest).items():
        families[sector].append((family, members))
    result = []
    while any(families.values()):
        for sector, queue in families.items():
            if queue:
                family, members = queue.popleft()
                result.extend(dict(sector=sector, family=family, helicity=h, legs=legs)
                              for h, legs in members.items())
    return result


def prepare(work, shards, base_seed):
    files = [work/'native', work/'manifest.tsv', work/'seeds/sewing-inputs.json', *sorted((work/'seeds').glob('*.mdl'))]
    files.extend(model_inputs(work/'checkout/models', 2))
    files.extend(model_inputs(work/'checkout/tests/reference-models/calchep', 1))
    receipt = read(work/'seeds/sewing-inputs.json')
    expected = {1: {'amps1.mdl', 'amps2.mdl'}, 2: {'amps1.mdl', 'amps2.mdl'}, 3: {'amps1.mdl'}}
    selected = expected.get(receipt['schema'])
    actual = {p.name: file_digest(p) for p in (work/'seeds').glob('*.mdl')}
    if ({name for name in actual if name.startswith('amps')} != selected
            or set(receipt['inputs']) != selected or actual != receipt['files']):
        raise ValueError('Rebuild the restricted model directory before initializing the campaign')
    signature = {str(p.relative_to(work)):file_digest(p) for p in files}
    study = work/'study'
    study.mkdir(exist_ok=True)
    with locked(study/'init.lock'):
        plan = order(work/'manifest.tsv')
        original = {}
        with (work/'manifest.tsv').open() as stream:
            for index, row in enumerate(csv.DictReader(stream, delimiter='\t')):
                original[row['family'],row['helicity']] = index
        for row in plan:
            row['index'] = original[row['family'],row['helicity']]
            row['seed'] = base_seed + row['index']
        prepared = dict(shards=shards, points=POINTS, files=signature, rows=plan)
        path = study/'plan.json'
        if path.exists() and read(path) != prepared:
            raise ValueError('Different inputs, seed, or partitions. Use a new campaign or revision.')
        if not path.exists():
            dump(path, prepared)
    return prepared


def case_path(work, row):
    return work/'study'/row['sector']/row['family']/row['helicity']


def verify_inputs(work, plan):
    for name, expected in plan['files'].items():
        if file_digest(work/name) != expected:
            raise ValueError(f'Campaign input changed: {name}')


def execute(argv, path, seconds):
    with (path/'run.log').open('w') as log:
        started = time.monotonic()
        proc = subprocess.Popen([str(v) for v in argv], stdout=log, stderr=subprocess.STDOUT,
                                start_new_session=True)
        try:
            rc = proc.wait(timeout=seconds)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            return 'TIMEOUT', time.monotonic()-started
        return rc, time.monotonic()-started


def run_stage(work, row, stage, workers):
    case = case_path(work,row)
    case.mkdir(parents=True,exist_ok=True)
    dest = case/(stage+'.json')
    with locked(case/(stage+'.lock')):
        if dest.exists():
            return read(dest)
        frozen = None
        if stage != 'freeze':
            previous = case/'freeze.json'
            if not previous.exists():
                raise RuntimeError(f'Awaiting frozen amplitude for {case}')
            frozen = read(previous)
            if frozen['status'] != 'DIRECT_FROZEN':
                record = dict(status='NO_FROZEN_CANDIDATE', reason=frozen['status'])
                dump(dest,record)
                return record
        invocation = Path(tempfile.mkdtemp(prefix=stage+'-',dir=case))
        out = invocation/'output'
        flags = ['--freeze-only'] if stage == 'freeze' else [
            '--screen-frozen' if stage == 'screen' else '--audit-frozen', work/frozen['output']]
        cmd = [work/'native', work/'checkout', out, POINTS, row['seed'], workers,
               '--method','direct','--seeds',work/'seeds',*flags,*row['legs']]
        if frozen and file_digest(work/frozen['output']/'amplitude.expr') != frozen['graph_sha256']:
            raise RuntimeError('Frozen graph checksum changed')
        rc, elapsed = execute(cmd,invocation,LIMIT[stage])
        marker = out/'status'
        status = marker.read_text().strip() if marker.exists() else 'NO_RECEIPT'
        valid_success = {'freeze':'DIRECT_FROZEN', 'screen':'SCREEN_AGREES','audit':'NATIVE_PASS'}[stage]
        if rc == 'TIMEOUT':
            status = 'TIMEOUT'
        elif status == valid_success and rc != 0:
            status = 'INVALID_RECEIPT'
        graph = out/'amplitude.expr'
        digest = file_digest(graph) if graph.is_file() else None
        if status == 'DIRECT_FROZEN' and not digest:
            status = 'INVALID_RECEIPT'
        if status == 'NATIVE_PASS':
            if not native_pass(out,row['legs'],POINTS,row['seed']) or digest != frozen['graph_sha256']:
                status = 'INVALID_RECEIPT'
        record = dict(status=status, output=str(out.relative_to(work)), seconds=round(elapsed,3),
                      graph_sha256=digest, input_graph_sha256=frozen['graph_sha256'] if frozen else None,
                      exit=rc, seed=row['seed'], job=os.environ.get('SLURM_JOB_ID'),host=socket.gethostname())
        if status == 'NATIVE_PASS':
            link=work/'sectors'/row['sector']/row['family']/'native'/row['helicity']
            link.parent.mkdir(exist_ok=True,parents=True)
            if link.is_symlink():
                prior = link.resolve()
                if file_digest(prior/'amplitude.expr') != digest or not native_pass(prior,row['legs'],POINTS,row['seed']):
                    raise ValueError(f'A different native result is already published in {link}')
                record['output'] = str(prior.relative_to(work))
            else:
                link.symlink_to(os.path.relpath(out,link.parent),target_is_directory=True)
        dump(dest,record)
        print(row['index'], ','.join(row['legs']),stage,status,record['seconds'], flush=True)
        return record


def worker(work,phase,index,workers):
    plan = read(work/'study/plan.json')
    verify_inputs(work,plan)
    if not 0 <= index < plan['shards']:
        raise ValueError('Shard index outside the campaign')
    for row in plan['rows'][index::plan['shards']]:
        if (work/'STOP').exists():
            raise RuntimeError('Campaign paused')
        if phase == 'probe':
            run_stage(work,row,'freeze',workers)
            run_stage(work,row,'screen',workers)
        else:
            run_stage(work,row,'audit',workers)


def summarize(work, mark_finished=False):
    plan=read(work/'study/plan.json')
    totals={s:Counter() for s in STAGES}
    trouble=[]
    sector_totals=defaultdict(lambda:{s:Counter() for s in STAGES})
    for row in plan['rows']:
        for stage, expected in zip(STAGES,('DIRECT_FROZEN','SCREEN_AGREES','NATIVE_PASS')):
            p=case_path(work,row)/(stage+'.json')
            result=read(p) if p.is_file() else {'status':'PENDING'}
            state=result['status']
            totals[stage][state]+=1
            sector_totals[row['sector']][stage][state]+=1
            if state not in {expected,'PENDING'}:
                trouble.append(dict(index=row['index'],family=row['family'],helicity=row['helicity'],
                    legs=row['legs'],stage=stage,status=state,output=result.get('output')))
    if mark_finished and not totals['audit']['PENDING']:
        (work/'native-finished').touch()
    return dict(labels=len(plan['rows']), stages=totals, sectors=sector_totals, review=trouble)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=('init','work','summary'))
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--shards',type=int,default=768)
    p.add_argument('--seed',type=int,default=961813)
    p.add_argument('--phase',choices=('probe','audit'))
    p.add_argument('--index',type=int,default=int(os.environ.get('SLURM_ARRAY_TASK_ID','0')))
    p.add_argument('--workers',type=int,default=int(os.environ.get('SLURM_CPUS_PER_TASK','1')))
    p.add_argument('--mark-finished',action='store_true')
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    work=a.work.resolve()
    if a.action=='init':
        if a.shards<1: p.error('At least one shard is required')
        plan=prepare(work,a.shards,a.seed)
        print(len(plan['rows']),'cases across',a.shards,'shards')
    elif a.action=='work':
        if not a.phase or a.workers<1: p.error('Supply --phase and positive workers')
        worker(work,a.phase,a.index,a.workers)
    else:
        report=summarize(work,a.mark_finished)
        if a.output: dump(a.output,report)
        print(json.dumps(report['stages'],indent=2))
