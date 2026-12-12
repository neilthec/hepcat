"""Share unfinished six-point families across bounded Slurm arrays.

Use pool.py start --work DIR --parallel 16 to adopt an existing wave campaign.
The running array retains its slots until its tasks finish. Each new lane
has one active worker, and claims come from a sector-interleaved queue.
"""
import argparse
from collections import defaultdict
import datetime
import hashlib
from itertools import zip_longest
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

import campaign as c


def live_tasks():
    rows = c.capture('squeue', '--array', '--noheader', '-u', os.environ['USER'], '-o', '%F|%K|%T|%j')
    return [r.strip().split('|') for r in rows.splitlines() if r.strip()]


def unfinished(work, cfg, reserved, retry):
    sectors = defaultdict(list)
    deferred = []
    for (sector, family), members in c.inventory(work/'manifest.tsv').items():
        if cfg['sectors'] and sector not in cfg['sectors'] or family in reserved:
            continue
        folder = work/'sectors'/sector/family
        if cfg['external'] and c.external_pass(folder, members, cfg.get('with_calchep',False)):
            continue
        if not cfg['external'] and all(c.native_pass(folder/'native'/h, legs) for h, legs in members.items()):
            continue
        if (folder/'summary.json').exists() and c.read(folder/'summary.json')['errors'] and not retry:
            deferred.append([sector,family])
        else:
            sectors[sector].append([sector,family])
    # Every nonempty sector contributes one family before a sector receives its second slot.
    return [entry for row in zip_longest(*sectors.values()) for entry in row if entry], deferred


def existing(work, state, live):
    if not state or state.get('done') or not state.get('array'):
        return {}
    previous = c.read(work/('plan-%s.json' % state['plan']))[state['index']]
    held = {}
    for array, task, _, _ in live:
        if array == state['array']:
            if not task.isdigit() or int(task) >= len(previous[1]):
                raise RuntimeError('Cannot identify an active task in the earlier array')
            held[array+'_'+task] = previous[1][int(task)]
    return held


def policy(work, plan, cfg):
    if (work/'STOP').exists():
        return 'STOP file'
    if not c.disk_ok(work, cfg):
        return 'shared disk reserve reached'
    return c.halt_reason(work, plan)


def begin(work, cfg, parallel, chunk, fresh=False, retry=False):
    if parallel < 1 or chunk < 1:
        raise ValueError('Workers and tasks per array must be positive')
    limits = c.capture('scontrol','show','config')
    maximum = re.search(r'(?m)^MaxArraySize\s*=\s*(\d+)',limits)
    if not maximum or chunk > int(maximum[1]):
        raise ValueError('Could not confirm that the requested array fits MaxArraySize')
    pool = work/'pool'
    with c.locked(work/'dispatch.lock'), c.locked(work/'pool.lock'):
        old = {} if fresh else c.read(work/'state.json')
        if old.get('mode') == 'pool' and not retry:
            raise ValueError('Pool already initialized. Use resume.')
        if old and not retry and policy(work,old['plan'],cfg):
            raise ValueError('Previous campaign is paused: ' + policy(work,old['plan'],cfg))
        if retry:
            current=c.read(pool/'state.json')
            ids={k.split('_')[0] for k in current['prior_tasks']}
            prefix=slurm_name(work,current['plan'],0,0,'array').rsplit('-',3)[0]+'-'
            if any(row[0] in ids or row[3].startswith(prefix) for row in live_tasks()):
                raise ValueError('Wait for the current pool and its retained workers before retrying')
            if (work/'STOP').exists() or not c.disk_ok(work,cfg):
                raise ValueError('STOP file present or shared disk reserve reached')
        held = existing(work,old,live_tasks()) if old else {}
        if len(held) > parallel:
            raise ValueError('Existing workers exceed requested concurrency. Let them finish first.')
        planned, deferred = unfinished(work,cfg,set(held.values()),retry)
        plan = old.get('plan',0)+1
        runs=work/'pools'
        runs.mkdir(exist_ok=True)
        stage=Path(tempfile.mkdtemp(prefix='plan-%d-'%plan,dir=runs))
        for name in ('submissions','outcomes','tools'):
            (stage/name).mkdir()
        for name in ('pool.py','campaign.py','revision.py'):
            shutil.copy2(Path(__file__).resolve().parent/name,stage/'tools'/name)
        c.dump(stage/'plan.json', planned)
        c.dump(stage/'deferred.json',deferred)
        c.dump(stage/'old-state.json',old)
        c.dump(stage/'assignments.json',{})
        c.dump(stage/'state.json', dict(plan=plan, chunk=chunk, prior_tasks=held, lanes=[
            dict(generation=0, dependency=job) for job in list(held)+[None]*(parallel-len(held))]))
        link=runs/(stage.name+'.link')
        link.symlink_to(stage.relative_to(work))
        os.replace(link,pool)
        # Any existing legacy controller now observes a newer plan and exits.
        c.dump(work/'state.json', dict(mode='pool',plan=plan,index=-1))
    print('Queued',len(planned),'families;',len(deferred),'previous failures deferred;',len(held),'workers retained.',flush=True)
    resume(work,cfg)


def slurm_name(work, plan, lane, generation, role):
    key = hashlib.sha256(str(work).encode()).hexdigest()[:10]
    return 's6%s-%d-%d-%d-%s' % (key,plan,lane,generation,role)


def submit_once(work, cfg, plan, lane, generation, role, options):
    name = slurm_name(work,plan,lane,generation,role)
    receipt = work/'pool/submissions'/(name+'.json')
    if receipt.exists():
        saved = c.read(receipt)
        if 'job' in saved:
            return saved['job']
        # The client may have lost the reply after Slurm accepted the job.
        # Look up the unique name in the queue and in accounting before recovery.
        ids = {row[0] for row in live_tasks() if row[3] == name}
        history = c.capture('sacct','-X','-nP','-S',saved['date'],'--name',name,
                            '-u',os.environ['USER'],'-o','JobIDRaw,JobName%80,JobID')
        for line in history.splitlines():
            fields=line.split('|')
            if len(fields)>=3 and fields[1] == name:
                ids.add(fields[2].split('_')[0])
        if len(ids) != 1 or not next(iter(ids)).isdigit():
            raise RuntimeError('Unconfirmed Slurm submission. Inspect '+str(receipt)+' and Slurm before retrying.')
        job = ids.pop()
    else:
        saved = dict(date=datetime.date.today().isoformat(), name=name)
        c.dump(receipt,saved)
        worker = role=='array'
        args=[cfg['python'], str(work/'pool/tools/pool.py'),'worker' if worker else 'advance',
              '--work',str(work),'--lane',str(lane),'--generation',str(generation)]
        flags=['sbatch','--parsable','--export=ALL','--ntasks=1','--chdir',str(work),'--job-name',name]
        if cfg['partition']: flags += ['--partition',cfg['partition']]
        if cfg['account']: flags += ['--account',cfg['account']]
        reply = c.capture(*(flags + options + ['--wrap','exec '+shlex.join(args)]))
        job=reply.split(';',1)[0]
        if not job.isdigit():
            raise RuntimeError('Unexpected sbatch response for '+name+': '+repr(reply))
    c.dump(receipt,dict(saved,job=job))
    return job


def launch(work,cfg,state,index):
    pool=work/'pool'
    lane=state['lanes'][index]
    count=len(c.read(pool/'plan.json'))-len(c.read(pool/'assignments.json'))
    if count==0 or policy(work,state['plan'],cfg):
        return
    g=lane['generation']
    if not lane.get('array'):
        size=min(count,state['chunk'])
        args=['--array=0-%d%%1'%(size-1),'--cpus-per-task',str(cfg['cpus']),'--time',cfg['wall'],
              '--mem',cfg['mem'],'--output',str(work/'logs/pool-%A_%a.log')]
        if lane.get('dependency'): args+=['--dependency=afterany:'+lane['dependency']]
        lane['array']=submit_once(work,cfg,state['plan'],index,g,'array',args)
        c.dump(pool/'state.json',state)
    if not lane.get('controller'):
        args=['--dependency=afterany:'+lane['array'],'--cpus-per-task=1','--time=00:10:00','--mem=512M',
              '--output',str(work/'logs/pool-next-%j.log')]
        lane['controller']=submit_once(work,cfg,state['plan'],index,g,'next'+str(lane.get('recovery',0)),args)
        c.dump(pool/'state.json',state)


def interrupted(work,array):
    """Record scheduler outcomes for workers that died before writing their own receipt."""
    if not array: return
    pool=work/'pool'
    jobs={j:i for j,i in c.read(pool/'assignments.json').items()
          if j.startswith(array+'_') and not (pool/'outcomes'/(j+'.json')).exists()}
    if not jobs: return
    families=c.read(pool/'plan.json')
    try:
        history=c.capture('sacct','-X','-nP','-j',array,'-o','JobID,State,ExitCode')
    except subprocess.CalledProcessError:
        history=''
    accounting={parts[0]:parts[1:3] for parts in (row.split('|') for row in history.splitlines()) if len(parts)>=3}
    for job,i in jobs.items():
        sector,family=families[i]
        outcome,code=accounting.get(job,('UNKNOWN',''))
        c.dump(pool/'outcomes'/(job+'.json'),dict(sector=sector,family=family,exit=None,
               scheduler_state=outcome,scheduler_exit=code,validation='unverified at worker exit'))


def advance(work,cfg,state,index,generation):
    if state['lanes'][index]['generation']==generation:
        interrupted(work,state['lanes'][index].get('array'))
        state['lanes'][index]=dict(generation=generation+1)
        c.dump(work/'pool/state.json',state)
        launch(work,cfg,state,index)


TERMINAL={'COMPLETED','FAILED','CANCELLED','TIMEOUT','PREEMPTED','NODE_FAIL','OUT_OF_MEMORY',
          'BOOT_FAIL','DEADLINE','REVOKED','SPECIAL_EXIT'}


def finished(job):
    rows=c.capture('sacct','-X','-nP','-j',job,'-o','State').splitlines()
    return bool(rows) and all(r.split('|')[0].split()[0].split('+')[0] in TERMINAL for r in rows if r.strip())


def resume(work,cfg):
    pool=work/'pool'
    with c.locked(work/'pool.lock'):
        state=c.read(pool/'state.json')
        why=policy(work,state['plan'],cfg)
        if why:
            print('Pool paused:',why)
            return
        live={row[0] for row in live_tasks()}
        for index,lane in enumerate(state['lanes']):
            a,b=lane.get('array'),lane.get('controller')
            if b and b not in live:
                if a not in live and finished(a) and finished(b):
                    advance(work,cfg,state,index,lane['generation'])
                    continue
                if a in live and finished(b):
                    lane.pop('controller')
                    lane['recovery']=lane.get('recovery',0)+1
                    c.dump(pool/'state.json',state)
            launch(work,cfg,state,index)
    print('Pool has',len(state['lanes']),'lanes;',len(c.read(pool/'assignments.json')),'families assigned.',flush=True)


def claim(work,cfg,index,generation,job):
    pool=work/'pool'
    with c.locked(work/'pool.lock'):
        state=c.read(pool/'state.json')
        if state['lanes'][index]['generation']!=generation or policy(work,state['plan'],cfg):
            return None
        tasks=c.read(pool/'assignments.json')
        families=c.read(pool/'plan.json')
        if job not in tasks:
            if len(tasks)>=len(families): return None
            tasks[job]=len(tasks)
            c.dump(pool/'assignments.json',tasks)
        return [state['plan'],*families[tasks[job]]]


def worker(work,cfg,index,generation):
    job=os.environ['SLURM_ARRAY_JOB_ID']+'_'+os.environ['SLURM_ARRAY_TASK_ID']
    row=claim(work,cfg,index,generation,job)
    if row is None: return 0
    plan,sector,family=row
    end=work/'pool/outcomes'/(job+'.json')
    if end.exists(): return c.read(end)['exit']
    print('Constructing',sector,family,flush=True)
    rc=c.family_worker(work,cfg,sector,family,plan)
    c.dump(end,dict(sector=sector,family=family,exit=rc))
    return rc


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action',choices=('start','resume','retry','worker','advance','status'))
    ap.add_argument('--work',required=True,type=Path)
    ap.add_argument('--parallel',type=int,default=16)
    ap.add_argument('--chunk',type=int,default=8)
    ap.add_argument('--lane',type=int)
    ap.add_argument('--generation',type=int)
    a=ap.parse_args()
    w=a.work.resolve()
    cfg=c.read(w/'config.json')
    if a.action in ('start','retry'):
        begin(w,cfg,a.parallel,a.chunk,retry=a.action=='retry')
    elif a.action=='resume':
        resume(w,cfg)
    elif a.action=='worker':
        return worker(w,cfg,a.lane,a.generation)
    elif a.action=='advance':
        with c.locked(w/'pool.lock'):
            advance(w,cfg,c.read(w/'pool/state.json'),a.lane,a.generation)
    else:
        c.status(w,cfg)
        pool=w/'pool'
        s=c.read(pool/'state.json')
        outcomes=[c.read(f)['exit'] for f in (pool/'outcomes').glob('*.json')]
        print('Pool totals: %d planned families, %d assigned, %d successful exits, %d failed, %d interrupted or unverified, %d previous failures deferred, %d adopted jobs.' %
              (len(c.read(pool/'plan.json')),len(c.read(pool/'assignments.json')),outcomes.count(0),
               sum(v not in (0,None) for v in outcomes),outcomes.count(None),len(c.read(pool/'deferred.json')),len(s['prior_tasks'])))
        why=policy(w,s['plan'],cfg)
        if why: print('Pool paused:',why)
    return 0


if __name__=='__main__':
    sys.exit(main())
