#!/usr/bin/env python3
"""Check the actual SPINAS and host crossing delivered for each model-1 reaction.

Run from the repository root with --build BUILD. Redirect stdout to a TSV.
This generates projects and checks the manifests. It never awards numerical
validation credit, even when two processes have the same analytic family.
"""
import argparse
from collections import Counter
import csv
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'tests/checks/loop-inventory'))
from reference import bar


def table(filename):
    with filename.open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def key(legs):
    """The beam and daughter multisets separately, never sorted together."""
    check(len(legs) == 4, f'Expected two beams and two daughters, got {legs}')
    return tuple(sorted(legs[:2])), tuple(sorted(legs[2:]))


def crossed(legs):
    """Cross the last two legs. This operation is its own inverse."""
    a, b, c, d = legs
    return a, b, bar(c), bar(d)


def process(legs):
    return ' '.join(legs[:2]) + ' -> ' + ' '.join(legs[2:])


def scattering_requests(families, crossings):
    """Check multiplicities, conjugation, crossings and inverses in the C++ scan."""
    by_name = {row['family']: row for row in families}
    check(len(by_name) == len(families), 'Repeated family')
    expected = set()
    for name, row in by_name.items():
        choices = set(combinations(name.split(), 2))
        check(len(choices) == int(row['open_scatterings']), 'Missing beam pair in ' + name)
        expected.update((name, beams) for beams in choices)

    requests = {}
    for row in crossings:
        name = row['family']
        fields = name.split()
        indices = tuple(int(i) - 1 for i in row['incoming_indices'])
        check(len(indices) == 2 and 0 <= indices[0] < indices[1] < 4, 'Bad beam indices for ' + name)
        beams = tuple(fields[i] for i in indices)
        rest = tuple(f for i, f in enumerate(fields) if i not in indices)
        legs = crossed(beams + rest)
        check((name, beams) in expected, 'Duplicate or unexpected beam pair for ' + name)
        expected.remove((name, beams))
        check(legs == tuple((row['incoming'] + ' ' + row['outgoing']).split()),
              'Incorrect crossed species in ' + str(row))
        k = key(legs)
        check(k not in requests, 'Repeated reaction ' + process(legs))
        requests[k] = (legs, name, row['incoming_indices'])
    check(not expected, f'Missing crossings: {sorted(expected)}')
    for k, (legs, name, indices) in requests.items():
        check(k[::-1] in requests, 'Missing inverse of ' + process(legs))
        inverse, inverse_name, _ = requests[k[::-1]]
        check(by_name[name]['role'] == by_name[inverse_name]['role'],
              'Unequal role for inverse of ' + process(legs))
        yield dict(family=name, role=by_name[name]['role'], incoming_indices=indices,
                   process=process(legs), inverse=process(inverse),
                   all_incoming=' '.join(crossed(legs)))


def describe(request, projections, host):
    """Check the physical crossing of the common host and any other SPINAS clients."""
    order = request['all_incoming']
    target = key(crossed(order.split()))
    matching = []
    for p in projections:
        canonical = p['canonical_all_incoming'].split()
        check(p['requested_all_incoming'] == order and sorted(canonical) == sorted(order.split()),
              'Manifest does not belong to ' + order)
        if key(crossed(canonical)) == target:
            matching.append(p['project'])
    check(projections, 'Empty export for ' + order)
    status = host['status']
    info = dict(spinas_projects=','.join(sorted(set(matching))), host_status=status,
                exported_process='', provider='', weight='', reason='')
    if request['role'] == 'one-adjoint':
        check(status == 'unavailable' and set(matching) == {'color-zero'},
              'Unexpected host for one-adjoint control ' + order)
        info.update(host_status='color-control', reason=host['reason'])
    elif status == 'unavailable':
        # Preserve the actual reason. An unavailable result is never proof of a zero.
        info.update(reason=host['reason'])
    elif status == 'available':
        legs = host['legs']
        check(host['incoming_count'] == 2 and sorted(crossed(legs)) == sorted(order.split()),
              'Wrong exported family for ' + order)
        info['exported_process'] = process(legs)
        if key(legs) == target:
            check(matching, 'Host lacks a corresponding SPINAS project for ' + order)
            info.update(provider=host['provider'], weight=host['weight'])
        else:
            info['host_status'] = 'different-crossing'
    else:
        raise ValueError('Unknown host status for ' + order)
    return {**request, **info}


def audit(build, models, work, check_guard=False):
    census = work / 'census'
    subprocess.run([build / 'hepcat-sm-loop-inventory', models, census],
                   check=True, stdout=sys.stderr)
    families = [r for r in table(census / 'families.tsv') if r['legs'] == '4']
    crossings = [r for r in table(census / 'crossings.tsv') if r['kinematics'] == 'scattering']
    requests = list(scattering_requests(families, crossings))
    check(Counter(r['role'] for r in requests) ==
          {'tree-present': 1407, 'no-tree': 146, 'one-adjoint': 198},
          'Model-1 census changed. Check the input model and crossing counts.')
    rows = []
    for request in requests:
        # One fresh SPINAS export per ordering. Reading a family-level cache
        # would conceal changes to the constructor's crossing selection.
        with tempfile.TemporaryDirectory(dir=work) as folder:
            path = Path(folder)
            cmd = [build / 'hepcat-loop', models, *request['all_incoming'].split(), '--spinas', path]
            done = subprocess.run(cmd, text=True, capture_output=True, timeout=120)
            check(done.returncode == 0, request['process'] + ': ' + done.stderr)
            rows.append(describe(request, table(path / 'process.tsv'),
                                 json.loads((path / 'integration.json').read_text())))
            if check_guard:
                actual = rows[-1]
                actual['initial_pair'] = actual['host_status']
                guarded = path / 'strict'
                result = subprocess.run([*cmd[:-1], guarded, '--require-crossing'],
                                        text=True, capture_output=True, timeout=120)
                if actual['host_status'] == 'available':
                    check(result.returncode == 0 and (guarded / 'run_hosts.py').is_file(),
                          'Missing matched host for '+request['process'])
                    for file in ('process.tsv', 'integration.json'):
                        check((guarded / file).read_bytes() == (path / file).read_bytes(),
                              'Guard changed project for '+request['process'])
                elif result.returncode == 0:
                    check(actual['host_status']=='different-crossing' and
                          (guarded / 'run_hosts.py').is_file(), 'Unexpected matching host')
                    alternate = describe(request,table(guarded/'process.tsv'),
                                         json.loads((guarded/'integration.json').read_text()))
                    check(alternate['host_status']=='available',
                          'Guard did not select requested beams for '+request['process'])
                    actual['initial_pair'] = alternate['host_status']
                else:
                    reason = ('different' if actual['host_status'] == 'different-crossing'
                              else 'unavailable')
                    message = ('beams differ' if reason == 'different'
                               else 'No default integration host')
                    check(result.returncode != 0 and not guarded.exists() and message in result.stderr,
                          'Unexpected guard result for '+request['process']+' '+result.stderr)
                    if reason == 'different':
                        check('different crossing' in done.stderr,
                              'Missing beam warning for '+request['process'])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, required=True, help='HEPCAT CMake build directory')
    parser.add_argument('--models', type=Path, default=ROOT / 'models')
    parser.add_argument('--scratch', type=Path, default=ROOT / 'tests/results')
    parser.add_argument('--check-guard', action='store_true',
                        help='Also test the public --require-crossing option for every request')
    parser.add_argument('--require-complete', action='store_true',
                        help='Fail for a missing host or different crossing outside the color controls')
    args = parser.parse_args()
    args.scratch.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.scratch) as work:
        rows = audit(args.build.resolve(), args.models.resolve(), Path(work), args.check_guard)
    out = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys(), delimiter='\t', lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
    for role in ('tree-present', 'no-tree', 'one-adjoint'):
        counts = Counter(r['host_status'] for r in rows if r['role'] == role)
        print(role, dict(counts), file=sys.stderr)
    if args.check_guard:
        counts = Counter(r['initial_pair'] for r in rows)
        print('With --require-crossing', dict(counts), file=sys.stderr)
    print('Export availability only. No point or integral was tested.', file=sys.stderr)
    missing = sum(r.get('initial_pair', r['host_status']) not in {'available', 'color-control'} for r in rows)
    if missing and args.require_complete:
        raise SystemExit(f'{missing} requested reactions lack a matching integration host')


if __name__ == '__main__':
    main()
