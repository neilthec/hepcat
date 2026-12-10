#!/usr/bin/env python3
"""Compare frozen spin sums to a captured independent CalcHEP matrix, replaying outliers in binary128."""
import argparse
import csv
import fcntl
import gzip
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile


def sha256(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            value.update(block)
    return value.hexdigest()


def read_precision_tool(root):
    path = root / 'source/internal/export/calchep-precision.py'
    spec = importlib.util.spec_from_file_location('hepcat_calchep_precision', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def extract_sources(archive, target):
    with tarfile.open(archive, 'r:gz') as package:
        for member in package:
            name = Path(member.name)
            if member.isdir() and name == Path('sources'):
                continue
            if not member.isfile() or name.parent != Path('sources') or name.suffix not in ('.h', '.c', '.inc'):
                raise ValueError('unexpected path in CalcHEP symbolic matrix archive')
            with (target/name.name).open('wb') as dest:
                shutil.copyfileobj(package.extractfile(member), dest)


def prepare(a, cache, mode, pdgs, precision):
    folder = cache / mode
    with (cache/'precision-build.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        completed = folder/'ready.json'
        if completed.is_file():
            evidence = json.loads(completed.read_text())
            if all(Path(p).is_file() for p in (evidence['library'], evidence['executable'])):
                return evidence
        settings = [s.split() for s in (cache/'cache.tsv').read_text().splitlines()]
        if [int(v) for k, v in settings if k == 'pdg'] != pdgs:
            raise ValueError('cached CalcHEP reference has different external particles')
        subprocess.run(['sha256sum', '--quiet', '-c', str(cache/'sha256')], cwd=cache, check=True)
        table = dict(settings)
        gcc = precision.binary128_compiler(a.gcc)
        folder.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='hepcat-ch-sources-', dir=os.getenv('TMPDIR')) as temp:
            sources = Path(temp)
            extract_sources(cache/'sources.tgz', sources)
            # Preserve the raw return code for each native input; a CalcHEP
            # numerical error also requests a replay when its output is finite.
            probe = precision.PROBE.replace('absolute_error\\n','absolute_error,calchep_error\\n')
            old = '%.17g\\n",row[0],row[1],row[2],value,relative,absolute);'
            new = '%.17g,%d\\n",row[0],row[1],row[2],value,relative,absolute,error);'
            if old not in probe:
                raise RuntimeError('unsupported CalcHEP replay helper format')
            probe = precision.render(probe.replace(old, new), {
                'LIBRARY_SUFFIX': table['suffix'], 'GG': repr(float(table['strong'])),
                'PDGS_C': ','.join(map(str, pdgs))})
            path = folder/'probe.c'
            path.write_text(probe)
            executable = folder/'probe'
            quad = mode == 'binary128'
            linked = ['-lquadmath'] if quad else []
            flags = ['-std=gnu99', '-fsigned-char', '-fPIC', '-O0', '-g0', '-I'+str(sources)]
            if quad:
                flags.append('-D_QUADGCC_')
                types = sources/'nType.h'
                types.write_text(re.sub(r'^\s*#\s*define\s+_LONG_\b.*$', '',
                                        types.read_text(), flags=re.M))
            with (folder/'build.log').open('w') as log:
                def run(cmd):
                    subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
                run([gcc, *flags, str(path), '-o', str(executable), '-lm', *linked, '-ldl'])
                library = cache/'native.so'
                if quad:
                    helper = folder/'sqme_aux.so'
                    library = folder/'matrix.so'
                    code = a.calchep.resolve()/'c_source/num'
                    run([gcc, *flags, '-shared', str(code/'sqme_aux.c'), str(code/'ferror.c'),
                         '-o', str(helper), '-lm', *linked])
                    # Link through a response file, so large processes do not exceed ARG_MAX.
                    objects = []
                    for source in sorted(sources.glob('*.c')):
                        obj = source.with_suffix('.o')
                        run([gcc, *flags, '-c', str(source), '-o', str(obj)])
                        objects.append(str(obj))
                    response = sources/'objects'
                    response.write_text('\n'.join('"'+p+'"' for p in objects)+'\n')
                    run([gcc, '-shared', '@'+str(response), str(helper), '-o', str(library), '-lm', *linked])
            evidence = {'mode': mode, 'gcc': gcc, 'library': str(library), 'executable': str(executable),
                        'library_sha256': sha256(library), 'probe_sha256': sha256(executable)}
            completed.write_text(json.dumps(evidence, indent=2)+'\n')
        return evidence


def run_matrix(cache, tool, rows, tolerance, folder):
    source, result = folder/'input.csv', folder/'reference.csv'
    with source.open('w') as stream:
        writer = csv.writer(stream)
        writer.writerow(['seed', 'hepcat', 'raw_reference', *[f'p{j}' for j in range(24)]])
        writer.writerows(rows)
    cmd = [tool['executable'], tool['library'], str(source), str(cache/'parameters.csv'), str(result),
           str(tolerance), '6']
    run = subprocess.run(cmd, capture_output=True, text=True)
    if run.returncode not in (0, 14):
        raise RuntimeError(f'CalcHEP matrix exited {run.returncode}: {run.stderr.strip()}')
    summary = json.loads(run.stdout)
    if summary['Points'] != len(rows) or (tool['mode'] == 'binary128' and summary['MantissaBits'] != 113):
        raise RuntimeError(f'incomplete precision replay: {summary}')
    with result.open() as stream:
        evaluated = {int(r['point']): (float(r['replayed_calchep']), int(r['calchep_error']))
                     for r in csv.DictReader(stream)}
    if set(evaluated) != {int(r[0]) for r in rows}:
        raise RuntimeError('matrix did not evaluate every submitted phase point')
    return evaluated, summary


def residual(x, y, error):
    if error or min(x, y) < 0 or not math.isfinite(x) or not math.isfinite(y):
        return math.inf
    return abs(x-y)/max(x, y) if max(x, y) else 0.


def compare(a):
    cache, folder = a.cache.resolve(), a.shard.resolve()
    if (cache/'READY').read_text().strip() != 'COMPLETE':
        raise ValueError('missing independently generated CalcHEP matrix cache')
    root = a.root.resolve()
    precision = read_precision_tool(root)
    mg = json.loads((folder/'mg-receipt.json').read_text())
    if mg.get('status') != 'MG_ONLY_PASS':
        raise ValueError('input spin sums have incomplete MadGraph coverage')
    expected = mg['identity']
    for name in ('metadata.tsv', 'spin-sums.csv.gz'):
        if sha256(folder/name) != mg['outputs'][name]:
            raise ValueError('frozen spin sums or external legs have changed')
    pdgs = [int(r[2]) for r in (line.split() for line in (folder/'metadata.tsv').read_text().splitlines())
            if r[0] == 'leg']
    with gzip.open(folder/'spin-sums.csv.gz', 'rt') as stream:
        reader = csv.reader(stream)
        if len(next(reader)) != 26:
            raise ValueError('invalid physical momenta file')
        rows = [[int(r[0]), float(r[1]), 0., *r[2:]] for r in reader]
    first, count = expected['first_seed'], expected['points']
    if len(rows) != count or [r[0] for r in rows] != list(range(first, first+count)):
        raise ValueError('mismatched CalcHEP input sequence')
    native = prepare(a, cache, 'native', pdgs, precision)
    with tempfile.TemporaryDirectory(prefix='hepcat-ch-replay-', dir=os.getenv('TMPDIR')) as scratch:
        normal, native_stats = run_matrix(cache, native, rows, a.tolerance, Path(scratch))
        outliers = []
        for r in rows:
            value, err = normal[r[0]]
            if residual(r[1], value, err) > a.tolerance:
                outliers.append([r[0], r[1], value, *r[3:]])
        extended, extended_stats, wide = {}, {}, {}
        if outliers:
            wide = prepare(a, cache, 'binary128', pdgs, precision)
            extended, extended_stats = run_matrix(cache, wide, outliers, a.tolerance, Path(scratch))
    failed, largest = 0, 0.
    with (folder/'calchep-residuals.tsv').open('w') as stream:
        stream.write('seed\thepcat\tcalcHEP\tcalcHEP113\traw_relative\tfinal_relative\tnative_error\tquad_error\n')
        for r in rows:
            seed, pred = r[:2]
            value, err = normal[seed]
            raw = residual(pred, value, err)
            final = raw
            if seed in extended:
                refined, err113 = extended[seed]
                final = residual(pred, refined, err113)
                stream.write(f'{seed}\t{pred:.17g}\t{value:.17g}\t{refined:.17g}\t{raw:.12g}\t'
                             f'{final:.12g}\t{err}\t{err113}\n')
            failed += final > a.tolerance
            largest = max(largest, final)
    report = dict(status='CH_PASS' if not failed else 'FAIL', requested_points=count, points=len(rows),
                  first_seed=first, failed=failed, native=native_stats, binary128=extended_stats,
                  replays=len(outliers), final_max=largest, relative_tolerance=a.tolerance,
                  absolute_tolerance=0, mg_receipt_sha256=sha256(folder/'mg-receipt.json'),
                  library_sha256=native['library_sha256'], binary128_sha256=wide.get('library_sha256'))
    temp = folder/'calchep-report.tmp'
    temp.write_text(json.dumps(report, indent=2)+'\n')
    temp.replace(folder/'calchep-report.json')
    print(json.dumps(report))
    if failed:
        raise RuntimeError(f'{failed} outstanding CalcHEP squared amplitudes at seeds in {folder}')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ('root', 'calchep', 'cache', 'shard'):
        cli.add_argument(key, type=Path)
    cli.add_argument('--gcc')
    cli.add_argument('--tolerance', type=float, default=1e-7)
    args = cli.parse_args()
    if not 0 < args.tolerance < 1:
        cli.error('relative tolerance must be strictly between zero and one')
    compare(args)
