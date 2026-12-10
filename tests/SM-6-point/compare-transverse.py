#!/usr/bin/env python3
"""Check every frozen massive-vector helicity and the full independent MadGraph sum."""
import argparse
from contextlib import ExitStack
import ctypes
import fcntl
import gzip
import hashlib
import json
import math
import os
import runpy
from pathlib import Path
import subprocess
import sys
import time


def frozen_metadata(directory):
    rows = [line.split('\t') for line in (directory / 'metadata.tsv').read_text().splitlines()]
    fields = {r[0]: r[1] for r in rows if len(r) == 2}
    legs = [(int(r[2]), float(r[3]), int(r[4])) for r in rows if r[0] == 'leg']
    parameters = {r[1]: float(r[2]) for r in rows if r[0] == 'parameter'}
    if len(legs) != 6 or any(s not in (0, 2) or m <= 0 for _, m, s in legs):
        raise ValueError('expected six fully massive scalar or vector legs')
    tag = tuple(int(fields[k]) for k in ('points', 'first_seed', 'basis_seed'))
    if tag != tuple(map(int, (directory / 'FROZEN').read_text().split())) or tag[0] <= 0:
        raise ValueError('inconsistent frozen prediction receipt')
    return legs, parameters, float(fields['normalization']), tag


def config(root, mg, legs, p):
    return {
        'ZeroWidths': True, 'MadGraphDirectory': str(mg),
        'MadGraphModel': str(root / 'tests/reference-models/madgraph/sm'),
        'PhysicalPDGs': [v[0] for v in legs], 'Masses': [v[1] for v in legs],
        'Parameters': [{'Name': k, 'Value': p[k]} for k in ('EE', 'SW', 'MW', 'MZ', 'Mh')],
        'ParameterRules': {'aEWM1': 4*math.pi/p['EE']**2, 'Gf': p['GF'], 'MZ': p['MZ'], 'lamWS': 0},
        'ParameterMap': {}, 'MassParameterPDGs': {'MW': [24], 'MZ': [23], 'Mh': [25]},
        'OptimizationLevel': 2, 'TimeConstraint': 14400,
    }


def madgraph(root, cache, settings, wide=False):
    cache.mkdir(parents=True, exist_ok=True)
    with (cache / 'build.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        card = cache / 'config.json'
        if card.exists() and json.loads(card.read_text()) != settings:
            raise ValueError('cached matrix has different external legs or model parameters')
        card.write_text(json.dumps(settings, indent=2) + '\n')
        generated = cache / 'generated'
        receipt = generated / ('precision-result.json' if wide else 'result.json')
        evidence = json.loads(receipt.read_text()) if receipt.exists() else {}
        if evidence.get('Status') != 'READY' or not Path(evidence.get('Library', '')).is_file():
            # The generator requires a fresh output directory. Keep an incomplete
            # setup for diagnosis while retrying only the stage that failed.
            stage = generated/'precision' if wide else generated
            if stage.exists():
                stage.rename(cache/f'failed-{stage.name}-{time.time_ns()}')
            command = [os.environ.get('HEPCAT_PYTHON', sys.executable),
                       str(root / 'source/internal/export/madgraph-runtime.py'),
                       '--config', str(card), '--output', str(generated)]
            if wide:
                command.append('--precision-replay')
            with (cache / ('build-wide.log' if wide else 'build.log')).open('a') as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
            evidence = json.loads(receipt.read_text())
        if evidence.get('Status') != 'READY':
            raise RuntimeError(f'unusable MadGraph matrix: {evidence}')
        library = ctypes.CDLL(evidence['Library'])
    if library.hepcat_mg_initialize() != 0:
        raise ValueError('could not initialize independent MadGraph model')
    doublep = ctypes.POINTER(ctypes.c_double)
    library.hepcat_mg_evaluate.argtypes = [doublep, ctypes.POINTER(ctypes.c_int), doublep]
    library.hepcat_mg_evaluate_sum.argtypes = [doublep, doublep]
    return library, hashlib.sha256(receipt.read_bytes()).hexdigest()


def relative(x, y):
    if min(x, y) < 0 or not all(map(math.isfinite, (x, y))):
        return math.inf
    return abs(x - y) / max(x, y) if max(x, y) else 0.


def labels(legs):
    vectors = [i for i, (_, _, s) in enumerate(legs) if s]
    for index in range(3**len(vectors)):
        helicities = [0] * len(legs)
        for leg in vectors:
            # The external HELAS polarization is conjugated on outgoing vector legs.
            helicities[leg] = (1 - index % 3) * (1 if leg < 2 else -1)
            index //= 3
        yield (ctypes.c_int * len(helicities))(*helicities)


def evaluate(library, point, state):
    value = ctypes.c_double()
    if state is None:
        library.hepcat_mg_evaluate_sum(point, ctypes.byref(value))
    else:
        library.hepcat_mg_evaluate(point, state, ctypes.byref(value))
    return value.value


def consume(args):
    root, folder, cache = (p.resolve() for p in (args.root, args.prediction, args.mg_cache))
    legs, pars, norm, (count, first, basis) = frozen_metadata(folder)
    settings = config(root, args.madgraph.resolve(), legs, pars)
    reference, receipt = madgraph(root, cache, settings)
    wide_reference = None
    states = list(labels(legs))
    keys = ('mg_fixed', 'mg_sum')
    raw_max = dict.fromkeys(keys, 0.)
    final_max = dict.fromkeys(keys, 0.)
    differences = []
    extra = set()
    with ExitStack() as context:
        points = context.enter_context((folder / 'points.tsv').open())
        amplitudes = context.enter_context((folder / 'fixed.tsv').open())
        # This compact file also permits deferred CalcHEP validation on the very same points.
        sums = context.enter_context(gzip.open(folder / 'spin-sums.csv.gz', 'wt'))
        sums.write('seed,prediction,' + ','.join(f'p{j}' for j in range(24)) + '\n')
        for expected in range(first, first + count):
            ps = points.readline().split()
            row = amplitudes.readline().split()
            if (len(ps) != 25 or len(row) != 1 + len(states)
                    or int(ps[0]) != expected or int(row[0]) != expected):
                raise ValueError(f'missing or mismatched frozen row {expected}')
            point = (ctypes.c_double * 24)(*map(float, ps[1:]))
            squared = list(map(float, row[1:]))
            spin_sum = math.fsum(squared)
            if any(not math.isfinite(x) or x < 0 for x in squared):
                raise ValueError(f'invalid frozen squared amplitude at seed {expected}')
            sums.write(','.join([str(expected), repr(norm*spin_sum), *ps[1:]]) + '\n')
            for j, state in enumerate([*states, None]):
                key, component = ('mg_sum', -1) if state is None else ('mg_fixed', j)
                v = spin_sum if state is None else squared[j]
                ref = evaluate(reference, point, state)
                error = relative(v, ref)
                raw_max[key] = max(raw_max[key], error)
                if error <= args.tolerance:
                    final_max[key] = max(final_max[key], error)
                    continue
                if wide_reference is None:
                    wide_reference, _ = madgraph(root, cache, settings, True)
                wide = evaluate(wide_reference, point, state)
                difference = relative(v, wide)
                differences.append((expected, key, component, v, ref, wide, error, difference))
                if difference > args.tolerance:
                    extra.add((expected, component))
        if points.readline() or amplitudes.readline():
            raise ValueError('extra frozen phase-space points or squared amplitudes')
    precise = {}
    if extra and args.replay:
        requests, output = folder/'replay-requests.tsv', folder/'replay-squared.tsv'
        requests.write_text(''.join(f'{s}\t{j}\n' for s, j in sorted(extra)))
        subprocess.run([str(args.replay.resolve()), str(root), str(folder), str(requests), str(output)], check=True)
        for line in output.read_text().splitlines():
            seed, component, value = line.split()
            k = int(seed), int(component)
            if k in precise:
                raise ValueError('duplicate precise prediction')
            precise[k] = float(value)
        if set(precise) != extra:
            raise ValueError('incomplete high-precision prediction replay')
    matched = {}
    if precise:
        # Before comparing tiny polarized amplitudes, feed both engines the same
        # precisely on-shell momenta and exactly matched independent model inputs.
        extension = runpy.run_path(str(Path(__file__).with_name('transverse-mg-chart.py')))
        phase = {int(r[0]): r[1:] for r in (line.split() for line in
                 Path(str(output)+'.momenta').read_text().splitlines())}
        matrix = extension['prepare'](cache, Path(str(output)+'.parameters'))
        for seed, component in precise:
            state = None if component < 0 else states[component]
            matched[seed,component] = extension['matrix'](matrix, phase[seed], state)
    failed = 0
    with (folder/'external-residuals.tsv').open('w') as out:
        out.write('seed\tcheck\tcomponent\tprediction\tmg\tmg113\tprediction160\tmg113_matched\traw_relative\tmg113_relative\tfinal_relative\n')
        for seed, key, component, v, ref, wide, error, difference in differences:
            p = precise.get((seed, component))
            match = matched.get((seed, component))
            final = relative(p, match) if p is not None else difference
            failed += int(final > args.tolerance)
            final_max[key] = max(final_max[key], final)
            out.write(f'{seed}\t{key}\t{component}\t{v:.17g}\t{ref:.17g}\t{wide:.17g}\t'
                      f'{"" if p is None else repr(p)}\t{"" if match is None else repr(match)}\t'
                      f'{error:.12g}\t{difference:.12g}\t{final:.12g}\n')
    total = dict(status='FAIL' if failed else 'MG_ONLY_PASS', requested_points=count, points=count,
                 first_seed=first, basis_seed=basis, fixed_helicities=len(states),
                 fixed_comparisons=count * len(states), summed_comparisons=count, failed=failed,
                 mg_receipt_sha256=receipt, mg_replays=len(differences), constructive_replays=len(precise), matched_kinematics_replays=len(matched),
                 relative_tolerance=args.tolerance, absolute_tolerance=0, legs=[v[0] for v in legs],
                 raw_max=raw_max, final_max=final_max, calchep_compared=0)
    (folder/'external-report.json').write_text(json.dumps(total, indent=2) + '\n')
    print(json.dumps(total))
    return int(failed > 0)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ('root', 'prediction', 'madgraph', 'mg_cache'):
        cli.add_argument(key, type=Path)
    cli.add_argument('--tolerance', type=float, default=1e-7)
    cli.add_argument('--replay', type=Path, help='160-bit HEPCAT executable for remaining discrepancies')
    args = cli.parse_args()
    if not 0 < args.tolerance < 1:
        cli.error('relative tolerance must be strictly between zero and one')
    sys.exit(consume(args))
