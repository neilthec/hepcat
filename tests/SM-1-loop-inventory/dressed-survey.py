#!/usr/bin/env python3
"""Add the HEPCAT jet correction to the three archived veto integrals.

From the repository root, list the indices in run order with --list.
Run once per selected index, with an independent seed for each family.

    python3 tests/SM-1-loop-inventory/dressed-survey.py --index 111 \
        --build build --spinas ../spinas --records tests/results/dressed
    python3 tests/SM-1-loop-inventory/dressed-survey.py \
        --records tests/results/dressed --combine tests/results/dressed.tsv

For the second survey, choose another records directory and add
--resolved-jets --draws 65536 --seed 220141 to both commands. The default
--dressed-veto accepts hard gluons recombined with a tagged jet. The resolved
survey also allows a third jet and requires two distinct hard flavor tags in
the added region. For the third, use --resolved-jets --central-tags
--draws 131072 --seed 315142 to require central tagged jet directions
in the hard region. All three surveys retain the original photon veto.

The increment is a single Monte Carlo estimate of the change of measurement
using real SPINAS amplitudes. Its sampling error is common to all three
columns. The MadGraph/MadLoop baseline plus this increment is a hybrid.
These totals do not represent new host integrations or a native MadFKS run.
"""
import argparse
import csv
import ctypes
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASELINE = HERE/'radiation-rates.tsv'
AUDIT = runpy.run_path(str(HERE/'radiation-report.py'))
HOSTS = ('mg', 'n_calchep', 'MadEvent')


def inventory():
    """Keep the original family numbers, with negative benchmarks first."""
    families = runpy.run_path(str(HERE/'radiation-survey.py'))['families']()
    rows = AUDIT['read_table'](BASELINE)
    if [(int(row['index']), row['group'], row['incoming_family']) for row in rows] != [
            (i, group, legs) for i, (group, legs) in enumerate(families)]:
        raise ValueError('The veto table and the radiation inventory differ')
    quarks = set('udcsbtUDCSBT')
    selected = [row for row in rows if quarks.intersection(row['incoming_family'].split())]
    if len(selected) != 135:
        raise ValueError('Expected all 135 quark families')
    for row in selected:
        for host in HOSTS:
            AUDIT['number'](row, host+'_pb')
            if AUDIT['number'](row, host+'_error_pb') <= 0:
                raise ValueError('Invalid veto uncertainty')
    return sorted(selected, key=lambda row: float(row['mg_pb']) >= 0)


def check_inputs(data, row, args):
    AUDIT['benchmark_inputs'](data)
    if AUDIT['process'](data, row['incoming_family']) != row['process']:
        raise ValueError('Different crossing from the veto table')
    provider = {'bosonpair':'boson_pair', 'semileptonic':'semileptonic_current',
                'quarkpair':'quark_pair', 'quarkcurrent':'quark_pair',
                'gluonquark':'gluon_quark'}[row['group']]
    resolved = args.resolved_jets
    guard = ((provider == 'quark_pair' and resolved) or
             (provider != 'semileptonic_current' and max(data['masses'][:2]) > min(data['masses'][2:])))
    minimum = 1.1*data['model']['mh'] if provider == 'quark_pair' else 0.
    if not (data['real_gluon'] is True and data['energy_GeV'] == 500
            and data['abs_cos_max'] == .8 and data['maximum_radiated_fraction'] == .04
            and data['provider'] == provider and data['radiation'] == 'massive subtraction'
            and data['transfer_guard'] is guard and data['minimum_recoil_GeV'] == minimum
            and data['qcd_only'] is False and data['tagged_jets'] is False
            and data.get('resolved_jets', False) is resolved and data['dressed_veto'] is (not resolved)
            and data.get('central_tags', False) is args.central_tags
            and data['tag_pt_GeV'] == (40 if resolved else 0) and data['jet_radius'] == args.jet_radius):
        raise ValueError('Wrong radiation or jet settings')


def settings(args, row):
    index = int(row['index'])
    return dict(index=index, process=row['process'], jet_radius=args.jet_radius,
                draws=args.draws, seed=args.seed+index,
                baseline_sha256=hashlib.sha256(BASELINE.read_bytes()).hexdigest())


def increment(library, draws, seed):
    sample = library.hc_jet_increment
    sample.argtypes = [ctypes.c_uint, ctypes.c_uint, ctypes.POINTER(ctypes.c_double)]
    sample.restype = ctypes.c_int
    out = (ctypes.c_double*2)(math.nan, math.nan)
    if sample(draws, seed, out) or not all(map(math.isfinite, out)) or out[1] <= 0:
        raise ValueError('Invalid jet increment or missing statistical error')
    return tuple(out)


def run(args, row):
    """Generate a fresh project and preserve only its small numerical record."""
    args.records.mkdir(parents=True, exist_ok=True)
    target = args.records/(row['index']+'.json')
    record = settings(args, row)
    build, models = args.build.resolve(strict=True), args.models.resolve(strict=True)
    print(row['index'], row['process'], flush=True)
    with tempfile.TemporaryDirectory(prefix='hepcat-dressed-') as folder:
        project = Path(folder).resolve()/'project'
        subprocess.run([build/'hepcat-loop', models, *row['incoming_family'].split(),
                        '--spinas', project], check=True)
        env = dict(os.environ)
        env.setdefault('HEPCAT_SM_HOST_ROOT', str(ROOT/'csource/sm_loop_hosts'))
        mode = '--resolved-jets' if args.resolved_jets else '--dressed-veto'
        subprocess.run([sys.executable, project/'run_hosts.py', '--build-only', '--build', build,
                        '--spinas', args.spinas.resolve(strict=True), '--models', models,
                        mode, *(['--central-tags'] if args.central_tags else []),
                        '--jet-radius', str(args.jet_radius),
                        '--jet-seed', str(record['seed']), '--jet-draws', str(args.draws)], check=True, env=env)
        host = project/'integration'
        data = json.loads((host/'inputs.json').read_text())
        check_inputs(data, row, args)
        path = Path((host/'provider/build/location').read_text().strip()).resolve(strict=True)
        if not path.is_relative_to(host):
            raise ValueError('SPINAS callback is outside the new integration directory')
        delta, error = increment(ctypes.CDLL(str(path)), record['draws'], record['seed'])
    record.update(increment_pb=delta, increment_error_pb=error, inputs=data)
    # Never replace a previously completed family or expose a partial record.
    with tempfile.NamedTemporaryFile(mode='w', dir=args.records, delete=False) as tmp:
        json.dump(record, tmp, indent=2, allow_nan=False)
        tmp.write('\n')
    try:
        os.link(tmp.name, target)
    finally:
        Path(tmp.name).unlink()
    print(f"Real increment {delta:.8g} +/- {error:.4g} pb", flush=True)


def combine(args, row, record):
    """Each veto calculation is independent of the common increment."""
    expected = settings(args, row)
    AUDIT['same_inputs']({k:record[k] for k in expected}, expected)
    check_inputs(record['inputs'], row, args)
    delta = AUDIT['number'](record, 'increment_pb')
    error = AUDIT['number'](record, 'increment_error_pb')
    # Both choices retain every old event and add a finite set of hard events.
    if delta < 0 or error <= 0:
        raise ValueError('Invalid real increment or sampling error')
    result = {k:row[k] for k in ('index', 'group', 'incoming_family', 'process')}
    measurement = ('central-tags' if args.central_tags else
                   'resolved-jets' if args.resolved_jets else 'dressed-veto')
    data = record['inputs']
    result.update(measurement=measurement, tag_pt_GeV=data['tag_pt_GeV'],
                  transfer_guard=data['transfer_guard'], minimum_recoil_GeV=data['minimum_recoil_GeV'],
                  draws=record['draws'], seed=record['seed'], jet_radius=record['jet_radius'],
                  increment_pb=delta, increment_error_pb=error)
    for host in HOSTS:
        result[host+'_veto_pb'] = x = float(row[host+'_pb'])
        result[host+'_veto_error_pb'] = dx = float(row[host+'_error_pb'])
        label = host+'_plus_spinas'
        result[label+'_pb'] = x + delta
        result[label+'_error_pb'] = math.hypot(dx, error)
    return result


def conjugate_pulls(results):
    """Compare increments only. Model 1 uses real, diagonal mixing."""
    def conjugate(p):
        if p in ('A', 'G', 'h', 'Z'):
            return p
        return {'W+':'W-', 'W-':'W+'}.get(p, p[0].swapcase()+p[1:])

    rows = {tuple(r['process'].split()):r for r in results}
    for (a,b,arrow,c,d), row in rows.items():
        other = rows.get((conjugate(a),conjugate(b),arrow,conjugate(c),conjugate(d)))
        if other and int(row['index']) < int(other['index']):
            error = math.hypot(row['increment_error_pb'], other['increment_error_pb'])
            pull = (row['increment_pb']-other['increment_pb'])/error
            yield abs(pull), row['index'], other['index']


def report(args, rows):
    results = []
    for row in sorted(rows, key=lambda r:int(r['index'])):
        path = args.records/(row['index']+'.json')
        results.append(combine(args, row, json.loads(path.read_text())))
    args.combine.parent.mkdir(parents=True, exist_ok=True)
    AUDIT['write_table'](args.combine, list(results[0]), results)
    print('All columns include the same HEPCAT increment. The MG column is a hybrid.')
    for host in HOSTS:
        before = [r for r in results if r[host+'_veto_pb'] < 0]
        value, err = host+'_plus_spinas_pb', host+'_plus_spinas_error_pb'
        negative = sum(r[value] < 0 for r in results)
        changed = sum(r[value] > 0 for r in before)
        robust = sum(r[value] > 2*r[err] for r in before)
        print(host, len(before), 'original negatives,', negative, 'now negative,',
              changed, 'changed to positive,', robust, 'above zero by over two sampling errors')
    print('Hybrid sample by group')
    mode = 'central' if args.central_tags else 'resolved' if args.resolved_jets else 'dressed'
    print(f'group families veto_negative {mode}_negative {mode}_below_minus_2_errors {mode}_above_2_errors')
    for group in sorted({r['group'] for r in results}) + ['total']:
        members = [r for r in results if group == 'total' or r['group'] == group]
        pulls = [r['mg_plus_spinas_pb']/r['mg_plus_spinas_error_pb'] for r in members]
        print(group, len(members), sum(r['mg_veto_pb'] < 0 for r in members),
              sum(x < 0 for x in pulls), sum(x < -2 for x in pulls), sum(x > 2 for x in pulls))
    # A positive central value alone does not establish numerical stability.
    imprecise = [r['index'] for r in results if r['increment_error_pb'] > .1*r['increment_pb']]
    print('Increment sampling errors above 10% for', len(imprecise), 'families', *imprecise)
    pulls = list(conjugate_pulls(results))
    if pulls:
        peak, left, right = max(pulls)
        rms = math.sqrt(math.fsum(t*t for t, _, _ in pulls)/len(pulls))
        print(f'{len(pulls)} charge-conjugate pairs, rms pull {rms:.3f}, '
              f'largest absolute pull {peak:.3f} for indices {left} and {right}')


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    op = p.add_mutually_exclusive_group(required=True)
    op.add_argument('--list', action='store_true')
    op.add_argument('--index', type=int)
    op.add_argument('--combine', type=Path, metavar='TABLE')
    p.add_argument('--records', type=Path)
    p.add_argument('--build', type=Path)
    p.add_argument('--models', type=Path, default=ROOT/'models')
    p.add_argument('--spinas', type=Path, default=ROOT.parent/'spinas')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--resolved-jets', action='store_true')
    mode.add_argument('--dressed-veto', action='store_false', dest='resolved_jets')
    p.set_defaults(resolved_jets=False)
    p.add_argument('--central-tags', action='store_true',
                   help='Require both tagged jets to be central in the added resolved region')
    p.add_argument('--draws', type=int, default=32768)
    p.add_argument('--seed', type=int, default=101007, help='The radiation index is added to this seed')
    p.add_argument('--jet-radius', type=float, default=.6)
    args = p.parse_args()
    if args.central_tags and not args.resolved_jets:
        p.error('--central-tags requires --resolved-jets')
    rows = inventory()
    if args.list:
        for row in rows:
            print(row['index'], row['group'], row['process'], sep='\t')
        return
    if args.records is None or not (0 < args.jet_radius <= 1 and 2 <= args.draws < 2**32
                                   and 0 < args.seed < 2**32-196):
        p.error('Set --records, 0 < radius <= 1 and valid unsigned draws and seeds')
    if args.combine:
        return report(args, rows)
    by_id = {int(row['index']):row for row in rows}
    if args.index not in by_id or args.build is None:
        p.error('Select a quark index from --list and provide --build')
    run(args, by_id[args.index])


if __name__ == '__main__':
    main()
