#!/usr/bin/env python3
"""Check generated boson-beam host projections against saved MadLoop events.

From the HEPCAT root, use python3 tests/checks/sm-boson-virtual.py --build BUILD
where BUILD contains hepcat-loop. Add --full to check the three-energy grid.
Use --poles-only for a faster check of the soft poles and physical
crossings of all 109 projects. The two SPINAS classes are generated
from model 1. No reference amplitude is passed to either executable.
"""
import argparse
import csv
from pathlib import Path
import math
import json
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def compile_probe(args, folder, mode):
    legs = ['A', 'A', 'W+', 'W-'] if mode == 'CHARGED_BOSON' else ['A', 'A', 'e', 'E']
    subprocess.run([args.build/'hepcat-loop', ROOT/'models', *legs, '--spinas', folder], cwd=folder.parent, check=True)
    with (folder/'CMakeLists.txt').open('a') as out:
        out.write(f"""
add_executable(probe "{HERE}/sm-boson-virtual.cpp")
target_include_directories(probe PRIVATE "{ROOT}/csource/sm_loop_hosts/particle")
target_compile_definitions(probe PRIVATE HC_{mode})
target_link_libraries(probe PRIVATE pair-core)
""")
    deployment = []
    for setting in (args.build/'CMakeCache.txt').read_text().splitlines():
        if setting.startswith('CMAKE_OSX_DEPLOYMENT_TARGET:') and setting.partition('=')[2]:
            deployment.append('-DCMAKE_OSX_DEPLOYMENT_TARGET=' + setting.partition('=')[2])
    subprocess.run(['cmake', '-S', folder, '-B', folder/'build', '-DCMAKE_BUILD_TYPE=Release',
                    f'-DHEPCAT_BUILD={args.build}', f'-DSPINAS_ROOT={args.spinas}', *deployment],
                   cwd=folder.parent, check=True)
    subprocess.run(['cmake', '--build', folder/'build', '--target', 'probe'],
                   cwd=folder.parent, check=True)
    return folder/'build/probe'


def events(mode, full):
    sources = [('charged-boson', '')] if mode == 'CHARGED_BOSON' else [
        (sector, order) for sector in ('neutral-charged', 'charged-current-boson')
        for order in ('ew-', 'qcd-')]
    data = {}
    for sector, order in sources:
        path = HERE/(sector+'-madloop')/(order+'averaged.csv')
        with path.open() as stream:
            for row in csv.DictReader(stream):
                if not full and float(row['energy']) != 500:
                    continue
                key = row['process'], row.get('field', 'W+')
                event = row['energy'], row['cosine'], row['mu']
                record = data.setdefault(key, {}).setdefault(event, {})
                if order in record:
                    raise ValueError(f'Duplicate reference in {path}')
                record[order] = tuple(float(row[col]) for col in ('born', 'ir_re', 're'))
    n = 3 if full else 1
    charged = mode == 'CHARGED_BOSON'
    if len(data) != (7 if charged else 102) or any(len(v) != n for v in data.values()):
        raise ValueError('Incomplete MadLoop grid')
    if sum('qcd-' in p for v in data.values() for p in v.values()) != (0 if charged else 60*n):
        raise ValueError('Incomplete MadLoop gluon corrections')
    return data


def check(exe, key, points):
    grid = ''.join(' '.join(coords)+'\n' for coords in points)
    result = subprocess.run([exe, ROOT/'models', *key], text=True, input=grid, cwd=exe.parent,
                            stdout=subprocess.PIPE, check=True)
    lines = [l.split()[1:] for l in result.stdout.splitlines() if l.startswith('Virtual ')]
    if len(lines) != len(points):
        raise ValueError(f'Missing event for {key}')
    peak = 0.
    for (coordinates, ref), line in zip(points.items(), lines):
        born, pole, finite = ref['ew-' if 'ew-' in ref else '']
        qcd = 'qcd-' in ref
        b, qp, qf = ref.get('qcd-', (born, 0., 0.))
        if not (born > 0 and math.isclose(b, born, rel_tol=1.e-9)):
            raise ValueError('Inconsistent MadLoop tree projections')
        # Only the last pair of outgoing legs can carry color.
        target = [born, pole, finite, 0., qp, qf, 0.] + [0.]*5 + [-4*born/3 if qcd else 0.]
        if len(line) != len(target):
            raise ValueError('Unexpected number of amplitudes')
        for col, (got, expected) in enumerate(zip(line, target)):
            delta = abs(float(got) - expected)/born
            if not delta <= 2.e-8:
                raise ValueError(f'{key} {coordinates} column {col}, {got} vs {expected}')
            peak = max(peak, delta)
    return peak


def soft_checks(args, mode, data, exe, root):
    grid = []
    expected = []
    with (HERE.parent/'SM-1-loop-inventory/four-point.tsv').open() as stream:
        for i, row in enumerate(csv.DictReader(stream, delimiter='\t')):
            kind = row['sample_selector'].split('.')[0]
            if kind != mode.lower().replace('_', ''):
                continue
            project = root/str(i)
            subprocess.run([args.build/'hepcat-loop', ROOT/'models', *row['family'].split(),
                            '--spinas', project], check=True, cwd=root, stdout=subprocess.DEVNULL)
            metadata = json.loads((project/'integration.json').read_text())
            a,b,c,d = metadata['legs']
            pair = a+b if mode == 'BOSON_PAIR' else a+b+c+d
            if (metadata['provider'] != mode.lower() or metadata['channel'] != pair or
                    sum(metadata['outgoing_charge_thirds']) != 0):
                raise ValueError(f"Bad crossing for {row['family']}")
            params = metadata['model']
            for coord, refs in data[pair,c].items():
                e,z,mu = coord
                born, ir, _ = refs['ew-' if 'ew-' in refs else '']
                if metadata['real_gluon'] != ('qcd-' in refs):
                    raise ValueError(f'Wrong radiation sector for {pair} {c}')
                grid.append([e, z, mu, params['alpha'], params['alpha_s'],
                             float(e)*metadata['maximum_radiated_fraction']/2,
                             int(metadata['real_gluon']), *metadata['masses'],
                             *metadata['outgoing_charge_thirds']])
                expected.append((pair,c,e, ir/born, refs.get('qcd-', (0,0,0))[1]/born))
    if len(expected) != sum(map(len, data.values())):
        raise ValueError('Incomplete boson project enumeration')
    result = subprocess.run([exe, '--poles'], text=True, check=True, cwd=root, stdout=subprocess.PIPE,
                            input=''.join(' '.join(map(str,row))+'\n' for row in grid))
    lines = result.stdout.splitlines()
    if len(lines) != len(expected):
        raise ValueError('Missing emitted poles')
    peak = 0.
    for line,(pair,c,e,ew,qcd) in zip(lines,expected):
        photon,gluon = map(float, line.split())
        delta = abs(photon+ew) + abs(gluon+qcd)
        if not delta <= 2.e-8:
            raise ValueError(f'MadLoop pole residual {pair} {c} at {e} GeV, {delta}')
        peak = max(peak,delta)
    print(mode, len(expected), 'soft pole comparisons, peak residual / Born', peak, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, required=True)
    parser.add_argument('--spinas', type=Path, default=ROOT.parent/'spinas')
    parser.add_argument('--scratch', type=Path, help='Temporary project parent (defaults to build)')
    parser.add_argument('--full', action='store_true')
    parser.add_argument('--poles-only', action='store_true')
    args = parser.parse_args()
    args.build = args.build.resolve(strict=True)
    args.spinas = args.spinas.resolve(strict=True)
    scratch = (args.scratch or args.build).resolve()
    scratch.mkdir(parents=True,exist_ok=True)
    for mode in ('CHARGED_BOSON', 'BOSON_PAIR'):
        data = events(mode, args.full)
        with tempfile.TemporaryDirectory(prefix='boson-host-', dir=scratch) as tmp:
            exe = compile_probe(args, Path(tmp)/'project', mode)
            soft_checks(args, mode, data, exe, Path(tmp))
            if args.poles_only:
                continue
            peak = 0.
            for key, points in data.items():
                delta = check(exe, key, points)
                print(mode, *key, len(points), 'maximum residual / Born', delta, flush=True)
                peak = max(peak, delta)
            print('Checked', len(data), 'families, peak', peak, flush=True)


if __name__ == '__main__':
    main()
