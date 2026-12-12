#!/usr/bin/env python3
"""Validate each complete family of directly sewn six-point expressions.

Use one frozen WORK containing manifest.tsv, checkout/, external, config.json,
sha256.txt, and sectors/SECTOR/FAMILY/native/HELICITY. Run several identical
Slurm workers. Each worker claims one ready family at a time. They drain the
queue after WORK/native-finished appears and honor WORK/STOP between families.

  python3 direct-external.py run --work WORK --workers 2
  python3 direct-external.py status --work WORK

The default six-point worker checks every MadGraph helicity and the sum.
Add --with-calchep to run a CalcHEP sum as well for the selected work.
New workers may use 'run --validator PATH' for queued families. Add
'--family FAMILY' to claim only that family's ready entry. These workers
share the original queue, locks and receipts with other validator builds.

An interrupted family can be retried from its exact immutable inputs. A failed
engine comparison is retained for inspection. To retry it after a diagnosed
fix, use 'retry --work WORK --family FAMILY' and rerun a worker. Corrected
native expressions in newly promoted attempt directories are detected on scan.
For a new exporter build, add '--validator PATH' to retry to check that family
immediately. The live workers keep their original binary and inputs.
"""
import argparse
from collections import Counter
from contextlib import contextmanager
import fcntl
import os
from pathlib import Path
import random
import runpy
import tempfile
import time

import campaign as c

POINTS = 100000


@contextmanager
def try_lock(file):
    with file.open('a') as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            yield False
        else:
            try:
                yield True
            finally:
                fcntl.flock(stream, fcntl.LOCK_UN)


def family_sources(folder, members, work):
    """Only the completed native publisher creates these links, atomically."""
    native = folder/'native'
    if not native.is_dir():
        return {}
    sources = {}
    for helicity in members:
        source = native/helicity
        if not source.is_symlink():
            return {}
        location = source.resolve(strict=True)
        try:
            sources[helicity] = str(location.relative_to(work))
        except ValueError:
            raise ValueError(f'Native attempt for {source} belongs to another campaign')
    return sources


def read_direct(source, legs):
    if not c.native_pass(source, legs, POINTS):
        raise ValueError(f'Incomplete signed receipt for {source}')
    if 'Requested method direct' not in (source/'inputs.txt').read_text().splitlines():
        raise ValueError(f'Unexpected construction method for {source}')
    if 'Method direct' not in (source/'construction.txt').read_text().splitlines():
        raise ValueError(f'Unexpected final method for {source}')
    with (source/'amplitude.expr').open('rb') as f:
        if f.readline(32) != b'HEPCAT-EXPRESSION-GRAPH 1\n':
            raise ValueError(f'Expected the directly sewn expression graph in {source}')
    return c.file_digest(source/'amplitude.expr')


def engine_outcomes(work, out, seed):
    """One unavailable engine must not hide a verified check from the other."""
    verify = runpy.run_path(str(work/'checkout/tests/SM-6-point/verify-external.py'))
    result = {}
    exits = out/'engine-exits.tsv'
    skipped = exits.is_file() and exits.read_text().splitlines() == [
        'configuration\tcalchep\tmadgraph', '0\tSKIPPED\t0']
    for engine in ('calchep','madgraph'):
        try:
            if engine == 'calchep' and skipped:
                result[engine] = dict(status='SKIPPED')
            elif engine == 'calchep':
                result[engine] = dict(status=verify['verify_calchep'](out,POINTS,seed), points=POINTS)
            else:
                helicities = verify['verify_madgraph'](out,POINTS,seed)
                result[engine] = dict(status='PASS', points=POINTS, helicities=helicities)
        except (OSError, ValueError, RuntimeError, KeyError, TypeError, IndexError, AssertionError) as error:
            result[engine] = dict(status='INCOMPLETE', detail=str(error))
    return result


def state_dir(work):
    path = work/'direct-external'
    for name in ('ready', 'locks', 'outcomes'):
        (path/name).mkdir(parents=True, exist_ok=True)
    return path


def refresh(work, path, catalog, interval):
    # One directory scan services every worker. A native producer can also
    # touch ready/FAMILY when it atomically publishes the last helicity.
    with try_lock(path/'scan.lock') as acquired:
        if not acquired:
            return False
        end = work/'native-finished'
        timestamp = path/'last-scan'
        if timestamp.exists():
            stamp = timestamp.stat().st_mtime
            if time.time()-stamp < interval and (not end.exists() or end.stat().st_mtime < stamp):
                return end.exists()
        saved = {file.name for file in (path/'outcomes').iterdir()}
        queued = {file.name for file in (path/'ready').iterdir()}
        for sector_dir in (work/'sectors').glob('*'):
            for family_dir in sector_dir.glob('*'):
                family = family_dir.name
                if family in queued or (sector_dir.name,family) not in catalog:
                    continue
                members = catalog[sector_dir.name,family]
                sources = family_sources(family_dir, members, work)
                if not sources:
                    continue
                if family in saved and c.read(path/'outcomes'/family)['sources'] == sources:
                    continue
                (path/'ready'/family).touch()
        timestamp.touch()
        return end.exists()


def run_family(work, path, folder, members, cfg, scratch, *, validator=None, retry=False):
    family = folder.name
    queue_entry = path/'ready'/family
    # Keep the family locked while either engine is running. A Slurm time
    # limit or node failure releases the lock and leaves the queue entry.
    with try_lock(path/'locks'/family) as acquired:
        if not acquired or (not retry and not queue_entry.exists()):
            return False
        sources = family_sources(folder,members,work)
        previous = path/'outcomes'/family
        if retry:
            # A retry must not expose this family to the original worker pool.
            # Keep the current outcome until independent verification succeeds.
            prior = c.read(previous) if previous.is_file() else {}
            if (validator is None or not sources or prior.get('status') in (None, 'EXTERNAL_PASS')
                    or prior.get('sources') != sources or prior.get('seed') != cfg['seed']
                    or prior.get('points') != POINTS or not prior.get('expression_sha256')):
                raise ValueError('Retry requires a failed outcome with the same native inputs and seed')
        if not sources:
            queue_entry.unlink()
            return True
        if not retry and previous.exists() and c.read(previous)['sources'] == sources:
            queue_entry.unlink()
            return True
        if validator is not None:
            validator = c.executable(validator)
        attempt = Path(tempfile.mkdtemp(dir=folder,prefix='external-attempt-'))
        frozen = attempt/'native'
        frozen.mkdir()
        record = dict(family=family, sources=sources, attempt=str(attempt.relative_to(work)),
                      points=POINTS, seed=cfg['seed'], job=os.getenv('SLURM_JOB_ID'))
        env = dict(os.environ)
        env.update(cfg['environment'])
        env['HEPCAT_TMPDIR'] = str(scratch)
        link = folder/'external'
        if not retry and link.is_symlink():
            # Previous attempts remain in place. The public link must refer
            # only to the currently promoted native expressions.
            link.unlink()
        try:
            hashes = {}
            for label, relative in sources.items():
                target = work/relative
                hashes[label] = read_direct(target, members[label])
                (frozen/label).symlink_to(target)
            record['expression_sha256'] = hashes
            if validator is None:
                rc = c.external_attempt(work,cfg,'direct',family,attempt,frozen,scratch,env)
            else:
                record.update(validator=str(validator), validator_sha256=c.file_digest(validator))
                if retry:
                    record['retry_of'] = prior['attempt']
                    if hashes != prior['expression_sha256']:
                        raise ValueError('Frozen expression changed since the failed attempt')
                rc = c.external_attempt(work,cfg,'direct',family,attempt,frozen,scratch,env,
                                        validator=validator)
                if (c.file_digest(validator) != record['validator_sha256']
                        or c.read(attempt/'external-input.json')['external_sha256'] != record['validator_sha256']):
                    raise ValueError('Validator changed during the comparison')
            record['exit_code'] = rc
            out = attempt/'external'
            record['engines'] = engine_outcomes(work,out,cfg['seed'])
            record['status'] = 'EXTERNAL_INCOMPLETE'
            if rc == 0 and c.marker(out) == 'EXTERNAL_PASS':
                mg = record['engines']['madgraph']
                ch = record['engines']['calchep']
                if (mg['status'] != 'PASS' or mg['helicities'] != len(members)
                        or ch['status'] not in ('PASS','PRECISION_REPLAY_PASS','SKIPPED')):
                    raise ValueError('Engine receipts failed verification')
                c.seal_external(out, frozen, members, cfg.get('with_calchep',False))
                if not c.external_pass(attempt,members):
                    raise ValueError('Incomplete external receipts')
                if c.read(out/'receipt-files.json')['native'] != hashes:
                    raise ValueError('Frozen expressions changed during validation')
                if family_sources(folder,members,work) == sources:
                    if link.exists() and not link.is_symlink():
                        raise ValueError(f'External directory belongs to an earlier campaign: {link}')
                    pending = attempt/'validated-family'
                    pending.symlink_to(out)
                    os.replace(pending,link)
                    record['status'] = 'EXTERNAL_PASS'
                else:
                    record['status'] = 'SUPERSEDED_INPUT'
            elif (attempt/'scratch.json').is_file() and c.read(attempt/'scratch.json')['state'].startswith('held'):
                record['status'] = 'PRECISION_HOLD'
        except (OSError, ValueError, KeyError, RuntimeError) as e:
            record.update(status='EXTERNAL_ERROR', error=str(e))
        c.dump(attempt/'direct-external.json',record)
        print(f"{family}: {record['status']} ({attempt.name})", flush=True)
        if retry and record['status'] != 'EXTERNAL_PASS':
            return False
        c.dump(previous, record)
        queue_entry.unlink(missing_ok=True)
        return True


def run(a, work, catalog, path):
    cfg = c.read(work/'config.json')
    cfg['cpus'] = a.workers
    if getattr(a, 'with_calchep', False):
        cfg['with_calchep'] = True
    cfg.setdefault('environment', {})
    cfg.setdefault('seed',961813)
    cfg.setdefault('min_free_gb',5)
    allocated = os.getenv('SLURM_CPUS_PER_TASK')
    if allocated and a.workers > int(allocated):
        raise ValueError('External workers exceed the allocated CPUs')
    scratch = Path(os.getenv('HEPCAT_TMPDIR') or os.getenv('SLURM_TMPDIR') or tempfile.gettempdir()).resolve()
    families = {family: (sector,members) for (sector,family),members in catalog.items()}
    if a.action == 'retry':
        if (work/'STOP').exists() or (work/'NO_EXTERNAL').exists():
            raise RuntimeError('External checks paused')
        if not c.disk_ok(work,cfg) or not c.disk_ok(scratch,cfg):
            raise RuntimeError('Shared or node storage reserve reached')
        sector,members = families[a.family]
        if not run_family(work,path,work/'sectors'/sector/a.family,members,cfg,scratch,
                          validator=a.validator, retry=True):
            raise SystemExit('Family busy or validation incomplete. Previous outcome retained.')
        return
    random_order = random.Random(os.getenv('SLURM_JOB_ID') or os.getpid())
    while not ((work/'STOP').exists() or (work/'NO_EXTERNAL').exists()):
        if not c.disk_ok(work,cfg) or not c.disk_ok(scratch,cfg):
            raise RuntimeError('Shared or node storage reserve reached')
        # Physics outliers remain available for replay. A shared installation
        # failure would affect every family and needs operator attention.
        faults = work/'faults-direct.json'
        if faults.exists():
            for reason,affected in c.read(faults).items():
                if not reason.startswith('protected precision') and len(affected) >= 3:
                    raise RuntimeError(f'{reason} affected {len(affected)} families')
        ended = refresh(work,path,catalog,a.poll_seconds)
        if a.family is not None:
            sector,members = families[a.family]
            if not run_family(work,path,work/'sectors'/sector/a.family,members,cfg,scratch,
                              validator=a.validator):
                raise SystemExit('Family busy or not queued.')
            outcome = path/'outcomes'/a.family
            if not outcome.exists() or c.read(outcome)['status'] != 'EXTERNAL_PASS':
                raise SystemExit('Family validation incomplete. See the saved outcome.')
            return
        ready = [p.name for p in (path/'ready').iterdir()]
        random_order.shuffle(ready)
        for family in ready:
            sector,members = families[family]
            if run_family(work,path,work/'sectors'/sector/family,members,cfg,scratch,
                          validator=a.validator):
                break
        else:
            # A killed lane releases its lock. The remaining lanes can pick
            # up that family's marker until the final queue drains.
            if ended and not ready:
                return
            if a.once:
                return
            time.sleep(a.poll_seconds)
            continue
        if a.once:
            return
    if a.family is not None:
        raise SystemExit('External checks paused.')


def status(work, catalog, path):
    families = {family for _, family in catalog}
    counts = Counter()
    engines = {name: Counter() for name in ('calchep', 'madgraph')}
    for receipt in (path/'outcomes').iterdir():
        if receipt.name not in families:
            continue  # Ignore temporary files from another worker's atomic write.
        outcome = c.read(receipt)
        counts[outcome['status']] += 1
        reports = outcome.get('engines')
        if reports is None and 'exit_code' in outcome:
            reports = engine_outcomes(work, work/outcome['attempt']/'external', outcome['seed'])
        for name, totals in engines.items():
            totals[(reports or {}).get(name, {}).get('status', 'UNAVAILABLE')] += 1
    return dict(families=len(catalog), ready_or_active=sum(1 for f in (path/'ready').iterdir() if f.name in families),
                native_finished=(work/'native-finished').exists(), families_by_status=dict(counts),
                engines={name: dict(totals) for name, totals in engines.items()})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=('run','status','retry'))
    p.add_argument('--work', required=True, type=Path)
    p.add_argument('--workers', type=int, default=2)
    p.add_argument('--poll-seconds', type=int, default=60)
    p.add_argument('--lane', type=int, help='Optional scheduler lane identifier')
    p.add_argument('--once', action='store_true', help='Process at most one eligible family')
    p.add_argument('--family', help='Claim just this queued family, or select a failed family for retry')
    p.add_argument('--validator', type=Path, help='Use this separate validator for new work or a retry')
    p.add_argument('--with-calchep', action='store_true', help='Add the CalcHEP polarization sum to these comparisons')
    a = p.parse_args()
    if a.with_calchep and (a.action=='status' or (a.action=='retry' and not a.validator)):
        p.error('--with-calchep needs a run or a retry with --validator')
    if min(a.workers,a.poll_seconds)<1:
        p.error('Workers and poll interval must be positive')
    work = a.work.resolve()
    catalog = c.inventory(work/'manifest.tsv')
    path = state_dir(work)
    if a.action=='status' and (a.validator is not None or a.family is not None):
        p.error('Select a family or validator only for run or retry')
    if (a.action=='retry' or a.family is not None) and a.family not in {f for _,f in catalog}:
        p.error('Supply an existing --family')
    if a.action=='run' or a.validator is not None:
        run(a,work,catalog,path)
    elif a.action=='status':
        print(status(work, catalog, path))
    else:
        with c.locked(path/'locks'/a.family):
            outcome = path/'outcomes'/a.family
            if not outcome.is_file() or c.read(outcome)['status']=='EXTERNAL_PASS':
                p.error('The family has no failed external outcome')
            outcome.unlink()  # The complete earlier attempt and its reports remain.
            (path/'ready'/a.family).touch()


if __name__ == '__main__':
    main()
