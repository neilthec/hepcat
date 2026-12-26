#!/usr/bin/env python3
"""Integrate the 45 inclusive charged-pair exports with n_calchep and MadEvent."""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent


def cases():
    pairs = []
    with (HERE.parent / 'four-point.tsv').open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            fields = row['sample_selector'].split('.')
            if fields[0] in {'gluonpair', 'ewpair', 'neutralpair'} and not fields[2].startswith('n'):
                pairs.append((row['family'], fields[1], fields[2]))
    if len(set(pairs)) != 45 or len(pairs) != 45:
        raise RuntimeError('Check the model-1 inclusive families')
    return pairs


def observable(data, family, beam, field):
    # Request and export orders may differ. Require the same physical crossing
    # including the first particle in each pair, for signed angular comparisons.
    pair = [beam, beam.capitalize(), field, field.capitalize()]
    params = data['model']
    spectrum = [172.5, 4.2, 1.3, .095, .00216, .0047, .0005, .105, 1.777]
    masses = {**dict.fromkeys(('ne', 'nm', 'nl'), 0.), **dict(zip('tbcsudeml', spectrum))}
    neutrino = beam.startswith('n')
    strong = field in 'udcsbt'
    if (data.get('status') != 'available' or data['channel'] != beam or
            data['provider'] != ('neutral_pair' if neutrino else 'pair_closed') or
            data.get('radiation') != ('inclusive final pair' if neutrino else None) or
            data.get('inclusive_qcd', False) != strong or
            data.get('weight') != ('NLO EW + QCD inclusive' if strong else 'NLO EW inclusive, no QCD') or
            data['energy_GeV'] != 500 or data['abs_cos_max'] != 1 or
            data['legs'] != pair or data['incoming_count'] != 2 or
            data['widths'] != 0 or data['pdf'] or
            data['masses'] != [masses[x.lower()] for x in pair] or
            params['fermions'] != spectrum or params['mh'] != 125 or
            params['mw'] != 80.385 or not math.isclose(params['mz'], 91.29214308315319, rel_tol=1e-13) or
            params['scale'] != params['mz'] or not math.isclose(params['alpha'], .31333**2/(4*math.pi), rel_tol=1e-13) or
            data.get('minimum_pair_mass_GeV') != (None if neutrino else 400)):
        raise ValueError('Unexpected inclusive export for ' + family)
    return ' '.join(pair[:2]) + ' -> ' + ' '.join(pair[2:])


def check_components(path, data, rates):
    """Reconstruct both reported integrals from their two unmodified surveys."""
    if not data.get("inclusive_qcd"):
        return
    check_signed_components(path, data, rates)


def check_signed_components(path, data, rates):
    """Check both signs and streams, including for scattering with a veto."""
    if data.get("sampling")!="signed smooth":
        raise ValueError("Missing signed integration prescription")
    with (path/"components.tsv").open() as f:
        pieces=list(csv.DictReader(f, delimiter="\t"))
    if len(pieces)!=4 or len(rates)!=2 or {r["host"] for r in rates}!={"n_calchep","MadEvent"}:
        raise ValueError("Missing signed survey components")
    for r in rates:
        rows=[p for p in pieces if p["host"]==r["host"]]
        if [p["square"] for p in rows]!=["positive","negative"]:
            raise ValueError("Missing or repeated survey")
        if [int(p["seed"]) for p in rows]!=[data["seed"],(data["seed"]+15039)%30080+1]:
            raise ValueError("Incorrect signed survey seeds")
        if any(int(p["calls"])<=0 or not (0<=float(p["pb"])<math.inf and
               0<=float(p["error_pb"])<math.inf) for p in rows):
            raise ValueError("Invalid survey input")
        value=float(rows[0]["pb"])-float(rows[1]["pb"])
        err=math.hypot(*(float(p["error_pb"]) for p in rows))
        if not (math.isclose(float(r["value_pb"]),value,rel_tol=1e-12)
                and math.isclose(float(r["error_pb"]),err,rel_tol=1e-12)
                and int(r["calls"])==sum(int(p["calls"]) for p in rows)):
            raise ValueError("Signed estimate differs from component surveys")


def collect(args):
    rows = []
    for i, (family, beam, field) in enumerate(cases()):
        path = args.records / str(i)
        data = json.loads((path / 'inputs.json').read_text())
        process = observable(data, family, beam, field)
        row = dict(index=i, family=family, process=process,
                   min_pair_mass_GeV=data.get('minimum_pair_mass_GeV', 0),
                   points=args.points, iterations=args.iterations, seed=args.seed+i)
        if any(data[k] != row[k] for k in ('points', 'iterations', 'seed')):
            raise ValueError('Mismatched sampling for ' + family)
        with (path / 'rates.tsv').open() as f:
            rates = list(csv.DictReader(f, delimiter='\t'))
        check_components(path, data, rates)
        if len(rates) != 2 or {r['host'] for r in rates} != {'n_calchep', 'MadEvent'}:
            raise ValueError('Missing or repeated host in ' + family)
        for rate in rates:
            host = rate['host']
            value, error = float(rate['value_pb']), float(rate['error_pb'])
            calls = int(rate['calls'])
            if not (rate['process'] == process and math.isfinite(value)
                    and 0 < error < math.inf and calls > 0):
                raise ValueError('Invalid estimate for ' + process)
            row[host+'_pb'] = value
            row[host+'_error_pb'] = error
            row[host+'_calls'] = calls
        row['host_pull'] = ((row['n_calchep_pb']-row['MadEvent_pb']) /
                            math.hypot(row['n_calchep_error_pb'], row['MadEvent_error_pb']))
        rows.append(row)
    out = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys(), delimiter='\t', lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
    print(f"{len(rows)} pairs of integrations. Largest host pull "
          f"{max(abs(r['host_pull']) for r in rows):.3g}.", file=sys.stderr)


def run(args):
    family, beam, field = cases()[args.index]
    project = args.project
    record = args.records / str(args.index)
    record.mkdir(parents=True, exist_ok=False)
    subprocess.run([args.build / 'hepcat-loop', args.models, *family.split(), '--spinas', project],
                   check=True)
    data = json.loads((project / 'integration.json').read_text())
    observable(data, family, beam, field)
    cmd = [sys.executable, '-B', project / 'run_hosts.py',
           '--build', args.build, '--models', args.models, '--spinas', args.spinas,
           '--calchep', args.calchep, '--madgraph', args.madgraph,
           '--points', str(args.points), '--iterations', str(args.iterations),
           '--seed', str(args.seed + args.index)]
    print(' '.join(map(str, cmd)), flush=True)
    subprocess.run(cmd, check=True)
    if data.get("sampling")=="signed smooth":
        shutil.copy2(project/'integration/components.tsv', record/'components.tsv')
    for name in ('inputs.json', 'rates.tsv'):
        shutil.copy2(project / 'integration' / name, record / name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--list', action='store_true')
    p.add_argument('--collect', action='store_true', help='Audit both host integrals for every case')
    p.add_argument('--index', type=int, choices=range(45))
    p.add_argument('--build', type=Path)
    p.add_argument('--models', type=Path, default=ROOT / 'models')
    p.add_argument('--spinas', type=Path)
    p.add_argument('--madgraph', type=Path)
    p.add_argument('--calchep', type=Path)
    p.add_argument('--project', type=Path)
    p.add_argument('--records', type=Path)
    p.add_argument('--points', type=int, default=128)
    p.add_argument('--iterations', type=int, default=4)
    p.add_argument('--seed', type=int, default=24671)
    args = p.parse_args()
    if args.list:
        for i, pair in enumerate(cases()):
            print(i, *pair, sep='\t')
    elif args.collect and args.records:
        collect(args)
    elif args.collect or None in vars(args).values():
        p.error('Supply --index, --project, --records and installation options')
    else:
        run(args)


if __name__ == '__main__':
    main()
