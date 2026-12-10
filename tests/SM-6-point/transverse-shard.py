#!/usr/bin/env python3
"""Run one deterministic MadGraph shard and keep the spin sums for the CalcHEP replay."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


def digest(path):
    with path.open('rb') as stream:
        value = hashlib.sha256()
        for block in iter(lambda: stream.read(1024*1024), b''):
            value.update(block)
    return value.hexdigest()


def main(a):
    if (a.reuse is None) != (a.reuse_checksums is None):
        raise ValueError('supply both the prior results and their input manifest')
    root = a.root.resolve()
    family = a.family
    for name in (a.predict, a.replay, a.compare):
        if not name.is_file():
            raise ValueError(f'missing executable or comparison driver {name}')
    if not 0 <= a.shard*a.size < a.total or min(a.size, a.total, a.workers) <= 0:
        raise ValueError('invalid shard or validation point count')
    if not a.sector_dir.is_dir():
        raise ValueError('missing family directory')
    base = a.start + a.shard*a.size
    count = min(a.size, a.total-a.shard*a.size)
    small = min(count, 4) if a.shard == 0 else count
    blocks = [(base, small)]
    if small != count:
        blocks.append((base+small, count-small))
    subprocess.run(['sha256sum', '--quiet', '-c', str(a.checksums.resolve())], check=True)
    evidence_hash = digest(a.checksums)
    for first, n in blocks:
        target = a.sector_dir.resolve()/f'{first}-{n}'
        target.mkdir(parents=True, exist_ok=True)
        with (target/'lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            state = target/'mg-receipt.json'
            identity = dict(family=family, legs=a.legs, first_seed=first, points=n,
                            basis_seed=a.basis, inputs_sha256=evidence_hash)
            if state.exists():
                old = json.loads(state.read_text())
                if old.get('identity') != identity:
                    raise ValueError('different frozen inputs or seeds for existing shard')
                if (old['status'] == 'MG_ONLY_PASS' and all(
                    (target/k).is_file() and digest(target/k) == v for k, v in old['outputs'].items()
                )):
                    continue
            old = (a.reuse.resolve()/target.name) if a.reuse else None
            reused = None
            if old and (old/'mg-receipt.json').exists():
                receipt = json.loads((old/'mg-receipt.json').read_text())
                prior = receipt['identity']
                if receipt['status'] == 'MG_ONLY_PASS' and all(prior[k] == identity[k] for k in
                        ('family', 'legs', 'first_seed', 'points', 'basis_seed')) and all(
                        (old/k).is_file() and digest(old/k) == v for k, v in receipt['outputs'].items()):
                    if prior['inputs_sha256'] != digest(a.reuse_checksums):
                        raise ValueError('unexpected original production inputs')
                    for name in receipt['outputs']:
                        shutil.copyfile(old/name, target/name)
                    part = target/'mg-receipt.tmp'
                    part.write_text(json.dumps(dict(status='MG_ONLY_PASS', identity=identity,
                        original_receipt_sha256=digest(old/'mg-receipt.json'), outputs=receipt['outputs']), indent=2)+'\n')
                    part.replace(state)
                    continue
            attempt = target/'running.json'
            attempt.write_text(json.dumps({**identity, 'slurm_job': os.getenv('SLURM_JOB_ID')})+'\n')
            with tempfile.TemporaryDirectory(prefix='hepcat-transverse-', dir=os.getenv('TMPDIR')) as tmp:
                frozen = Path(tmp)/'predictions'
                with (target/'madgraph.log').open('w') as log:
                    raw = ('FROZEN', 'metadata.tsv', 'points.tsv', 'fixed.tsv')
                    if old and all((old/name).is_file() for name in raw):
                        frozen.mkdir()
                        for name in raw:
                            shutil.copyfile(old/name, frozen/name)
                        reused = {k: digest(old/k) for k in raw}
                    else:
                        subprocess.run([str(a.predict.resolve()), str(root), str(frozen), str(n), str(first),
                                    str(a.basis), str(a.workers), *a.legs],
                                       check=True, stdout=log, stderr=subprocess.STDOUT)
                    run = subprocess.run([os.environ.get('HEPCAT_PYTHON', 'python3'), str(a.compare.resolve()),
                                          str(root), str(frozen), str(a.madgraph.resolve()), str(a.mg_cache.resolve()),
                                          '--replay', str(a.replay.resolve())], stdout=log, stderr=subprocess.STDOUT)
                names = ['FROZEN', 'metadata.tsv', 'external-report.json', 'external-residuals.tsv',
                         'spin-sums.csv.gz', 'replay-requests.tsv', 'replay-squared.tsv',
                         'replay-squared.tsv.momenta', 'replay-squared.tsv.parameters']
                outputs = {}
                for name in names:
                    if (frozen/name).is_file():
                        shutil.copyfile(frozen/name, target/name)
                        outputs[name] = digest(target/name)
                if run.returncode:
                    # A failed shard is small enough to keep its exact inputs and predictions.
                    for name in ('points.tsv', 'fixed.tsv'):
                        shutil.copyfile(frozen/name, target/name)
                    raise RuntimeError(f'comparison failed; raw values and seeds saved under {target}')
                report = json.loads((target/'external-report.json').read_text())
                rows = [r.split() for r in (frozen/'metadata.tsv').read_text().splitlines()]
                legs = [r for r in rows if r[0] == 'leg']
                if [r[1] for r in legs] != a.legs:
                    raise ValueError('frozen particle ordering does not match this family')
                spins = 3**sum(int(r[4]) == 2 for r in legs)
                expected = dict(status='MG_ONLY_PASS', points=n, first_seed=first, failed=0,
                                fixed_helicities=spins, fixed_comparisons=n*spins, summed_comparisons=n)
                if any(report[k] != v for k, v in expected.items()):
                    raise RuntimeError('incomplete MadGraph receipt')
                part = target/'mg-receipt.tmp'
                part.write_text(json.dumps(dict(status='MG_ONLY_PASS', identity=identity, reused_predictions=reused, outputs=outputs),
                                           indent=2)+'\n')
                part.replace(state)
                attempt.unlink()
                print(f'{family}: MadGraph passed seeds {first} through {first+n-1}', flush=True)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--family', required=True)
    for key in ('root', 'sector-dir', 'predict', 'replay', 'compare', 'mg-cache', 'madgraph', 'checksums'):
        cli.add_argument('--'+key, type=Path, required=True)
    for key, default in [('shard', None), ('workers', 1), ('total', 100000), ('size', 500),
                         ('start', 100001), ('basis', 5491)]:
        cli.add_argument('--'+key, type=int, default=default, required=default is None)
    cli.add_argument('--reuse', type=Path, help='receipts or failed frozen predictions from a prior run')
    cli.add_argument('--reuse-checksums', type=Path, help='frozen input manifest of that run')
    cli.add_argument('legs', nargs=6)
    main(cli.parse_args())
