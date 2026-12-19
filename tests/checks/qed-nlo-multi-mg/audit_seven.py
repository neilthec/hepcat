"""Compare independent MadLoop and HEPCAT seven-leg checks, preserving replays."""
import argparse
from collections import Counter, defaultdict
import csv
from math import fsum, isfinite
from pathlib import Path

from points import seeds
from setup import seven

ODD = 'aaaaaaa'
WEIGHTS = ('born', 'finite', 'single')


def read_hepcat(files):
    """Allow a later precision run to replace individual records."""
    hc = defaultdict(list)
    for path in files:
        with path.open() as f:
            for line in f:
                fields = line.strip().split(',')
                if len(fields) != 6 or fields[0] not in seven:
                    continue  # Ignore messages from the numerical libraries.
                proc, seed, h, *values = fields
                values = tuple(map(float, values))
                if not all(map(isfinite, values)):
                    raise ValueError(f'Nonfinite HEPCAT result in {path}: {line}')
                hc[proc, int(seed), int(h)].append((values, path.parent.name + "/" + path.name))
    return hc


def read_madloop(files):
    mg = defaultdict(list)
    for path in files:
        with path.open() as f:
            for row in csv.DictReader(f):
                if not row['check']:
                    raise ValueError(f'Incomplete row in {path}')
                row['source'] = path.parent.name + '/' + path.name
                mg[row['process'], int(row['seed']), int(row['helicity'])].append(row)
    return mg


def valid(row):
    return (int(row['return_code']) == 0 and 100 <= int(row['status']) < 400 and
            all(isfinite(float(row[k])) for k in (*WEIGHTS, 'double')))


def extended(row):
    # MadLoop's tens digit gives the precision used, including automatic rescue.
    return int(row['status']) // 10 % 10 == 2


def select(attempts):
    # Never select a reference by its agreement with the code under test.
    return max(reversed(attempts), key=lambda r: (valid(r), extended(r), int(r['status']) >= 200))


def differences(a, b, scale):
    return tuple(abs(x-y)/scale for x, y in zip(a, b))


def compare(proc, seed, h, attempts, hc):
    row = select(attempts)
    result = dict(row)
    result.update(extended=int(extended(row)), replayed=int(len(attempts) > 1),
                  attempts=len(attempts), statuses='|'.join(r['status'] for r in attempts),
                  cpu_total=fsum(float(r['seconds']) for r in attempts))
    checks = []
    if not valid(row):
        checks.append('unstable')
    states = hc[proc, seed, h]
    values, source = states[-1]
    result.update(hc_source=source, hc_replayed=int(len(states) > 1))
    if proc == ODD:
        result['abs_square'] = abs(float(row['finite']))
        result['hc_abs_square'] = abs(values[1])
        if max(result['abs_square'], result['hc_abs_square']) > 1e-22:
            checks.append('odd-residual')
    else:
        summed = hc[proc, seed, -1][-1][0]
        scale = summed[0]
        if scale <= 0:
            raise ValueError(f'Nonpositive spin-averaged Born for {proc} {seed}')
        reference = tuple(float(row[k]) for k in WEIGHTS)
        db, dv, dp = differences(values, reference, scale)
        initial = tuple(float(attempts[0][k]) for k in WEIGHTS)
        _, result['initial_dv'], result['initial_dp'] = differences(values, initial, scale)
        ds = abs(float(row['single']) - float(row['expected_single']))/scale
        dd = abs(float(row['double']))/scale
        result.update(hc_replay_delta=max(differences(values, states[0][0], scale)),
                      hc_born=values[0], hc_finite=values[1], hc_pole=values[2],
                      norm=scale, db=db, dv=dv, dp=dp, signed_pole_error=ds, double_error=dd)
        if db > 1e-8:
            checks.append('born')
        if dv > (1e-6 if h == -1 else 1e-5):
            checks.append('finite')
        if max(dp, ds) > 1e-7 or dd > 1e-8:
            checks.append('pole')
        if h == -1:
            real, path = hc[proc, seed, -2][-1]
            if real[0] <= 0:
                raise ValueError(f'Nonpositive real tree for {proc} {seed}')
            dr = abs(float(row['real'])/real[0]-1)
            dt = abs(float(row['tree_born'])/scale-1)
            result.update(hc_real_source=path, hc_real=real[0], real_relative=dr, tree_relative=dt)
            if max(dr, dt) > 1e-8:
                checks.append('tree')
            if float(row['soft_relative']) > 1e-4:
                checks.append('soft')
            # Only compare spin bases within the same calculation. A replay
            # can supply new helicities without recomputing the other basis.
            basis = dict((name, w) for w, name in hc.get((proc, seed, -3), []))
            for w, name in reversed(states):
                if name in basis:
                    result['ortho_source'] = name
                    result['ortho_residual'] = max(differences(w, basis[name], w[0]))
                    if result['ortho_residual'] > 1e-8:
                        checks.append('spin-basis')
                    break
    result['audit'] = '+'.join(checks) or 'pass'
    return result


def write_table(file, rows):
    with file.open('w', newline='') as f:
        if not rows:
            return
        out = csv.DictWriter(f, dict.fromkeys(key for row in rows for key in row))
        out.writeheader()
        out.writerows(rows)


def check_sums(groups, hc):
    """Make a reproducible precision-replay list without selecting by error sign."""
    plan = []
    for row in groups['sum'] + groups['fixed']:
        if row['audit'] != 'pass' and not row['extended']:
            plan.append(dict(process=row['process'], seed=row['seed'], helicity=row['helicity'],
                             reason=row['audit']))
    fixed = defaultdict(list)
    for row in groups['fixed']:
        fixed[row['process'], int(row['seed'])].append(row)
    sums = {(r['process'], int(r['seed'])): r for r in groups['sum']}
    grids = []
    for (proc, seed), rows in fixed.items():
        if len(rows) != 128:
            continue
        combined = tuple(fsum(float(r[w]) for r in rows)/4 for w in WEIGHTS)
        target = hc[proc, seed, -1][-1][0]
        db, dv, dp = differences(combined, target, target[0])
        ok = all(r['audit'] == 'pass' for r in rows)
        if ok and dv > 1e-6:
            for row in rows:
                if not row['extended'] and row['dv'] > 1e-7:
                    plan.append(dict(process=proc, seed=seed, helicity=row['helicity'],
                                     reason='summed-finite'))
        grid = dict(process=proc, seed=seed, born=combined[0], finite=combined[1],
                    single=combined[2], db=db, dv=dv, dp=dp, extended_count=sum(
                        r['extended'] for r in rows),
                    audit='pass' if ok and db <= 1e-8 and dv <= 1e-6 and dp <= 1e-7 else 'review')
        if (proc, seed) in sums:
            direct = tuple(float(sums[proc, seed][w]) for w in WEIGHTS)
            grid['mg_fixed_sum_residual'] = max(differences(combined, direct, target[0]))
        grids.append(grid)
    groups['grid'] = grids
    return plan


def audit(args):
    if args.count < 1 or any(h < 0 or h >= 128 for h in args.odd_helicities):
        raise ValueError('Choose a positive count and odd-photon helicities in 0..127')
    hc = read_hepcat(args.hepcat)
    mg = read_madloop(args.madloop)
    expected = [(p, s, h) for p in seven if p != ODD
                for s in seeds(p, args.start, args.count, args.accepted_only)
                for h in range(-1, 128)]
    expected.extend((ODD, args.start, h) for h in args.odd_helicities)
    groups = {'sum': [], 'fixed': [], 'odd': []}
    missing = []
    for key in expected:
        proc, seed, h = key
        required = [h] if proc == ODD else [h, -1] + ([-2] if h == -1 else [])
        absent = [str(i) for i in set(required) if (proc, seed, i) not in hc]
        if absent or key not in mg:
            missing.append(dict(process=proc, seed=seed, helicity=h,
                                missing_mg=int(key not in mg), missing_hc='|'.join(absent)))
            continue
        category = 'odd' if proc == ODD else ('sum' if h == -1 else 'fixed')
        groups[category].append(compare(*key, mg[key], hc))

    plan = check_sums(groups, hc)
    args.output.mkdir(parents=True, exist_ok=True)
    write_table(args.output/'recheck.csv', plan)
    write_table(args.output/'missing.csv', missing)
    failures = 0
    for category, rows in groups.items():
        write_table(args.output/(category+'.csv'), rows)
        bad = sum(r['audit'] != 'pass' for r in rows)
        failures += bad
        print(category, len(rows), 'flagged', bad, 'replayed', sum(r.get('replayed', 0) for r in rows),
              'statuses', dict(Counter(r['status'] for r in rows if 'status' in r)))
        for field in ('db', 'dv', 'dp', 'signed_pole_error', 'double_error', 'real_relative',
                      'tree_relative', 'soft_relative', 'ortho_residual', 'mg_fixed_sum_residual',
                      'abs_square', 'hc_abs_square', 'hc_replay_delta'):
            values = [float(r[field]) for r in rows if r.get(field) not in ('', None)]
            if values:
                print(f'  max {field} {max(values):.5g}')
    print('missing', len(missing), 'flagged', failures, 'replay requests', len(plan))
    return int(failures > 0 or len(missing) > 0)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--madloop', nargs='+', type=Path, required=True)
    parser.add_argument('--hepcat', nargs='+', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--start', type=int, default=1001)
    parser.add_argument('--count', type=int, default=5)
    parser.add_argument('--accepted-only', action='store_true')
    parser.add_argument('--odd-helicities', type=int, nargs='+', default=[0, 1, 3, 7, 21, 42, 63, 127])
    raise SystemExit(audit(parser.parse_args()))
