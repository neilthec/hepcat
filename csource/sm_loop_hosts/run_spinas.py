#!/usr/bin/env python3
"""Build the SPINAS client(s) and evaluate the selected model-1 family."""
import argparse
import csv
from pathlib import Path
import subprocess


def commands(row, models):
    kind = row['project']
    fields = row['selector'].split('.')
    point = ['500', '0.4']
    if kind == 'ww':
        yield ['--full', models, *point]
    elif kind == 'pairs':
        yield ['--ew', models, *point]
        if fields[0] == 'gluonpair':
            yield ['--gluon', models, *point]
    elif kind in {'charged-boson', 'gluon-fusion', 'gluon-current', 'neutral-boson',
                  'neutral-elastic', 'elastic-pair'}:
        yield [models, fields[1], *point]
    elif kind in {'neutral-pair', 'exchange-pair', 'leptonic-current',
                  'semileptonic-current', 'neutral-transfer', 'quark-leptons', 'pair-gluon'}:
        yield [models, fields[1], fields[2], *point]
    elif kind in {'four-gluon', 'boson-pair', 'gluon-quark', 'neutrino-boson',
                  'quark-pair', 'quark-current'}:
        yield [models, *point]
    else:
        # Some clients evaluate a table including the requested channel.
        yield [models]


def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, required=True, help='HEPCAT CMake build directory')
    parser.add_argument('--spinas', type=Path, required=True, help='SPINAS source directory')
    parser.add_argument('--models', type=Path, default=Path('models'))
    args = parser.parse_args()
    build = args.build.resolve(strict=True)
    settings = []
    for line in (build / 'CMakeCache.txt').read_text().splitlines():
        if line.startswith('CMAKE_OSX_DEPLOYMENT_TARGET:') and line.partition('=')[2]:
            settings.append('-DCMAKE_OSX_DEPLOYMENT_TARGET=' + line.partition('=')[2])
    spinas = args.spinas.resolve(strict=True)
    models = args.models.resolve(strict=True)
    with (root / 'process.tsv').open() as source:
        rows = list(csv.DictReader(source, delimiter='\t'))
    if not rows:
        raise ValueError('No process in process.tsv')
    done = set()
    for row in rows:
        directory = row['directory']
        if directory in done:
            continue
        if directory not in {'.', 'ww', 'qcd'}:
            raise ValueError('Invalid client directory')
        done.add(directory)
        client = root / directory
        out = client / 'build'
        print(f"Evaluating {row['project']} for {row['canonical_all_incoming']} (all incoming)", flush=True)
        subprocess.run(['cmake', '-S', client, '-B', out, '-DCMAKE_BUILD_TYPE=Release',
                        f'-DHEPCAT_BUILD={build}', f'-DSPINAS_ROOT={spinas}', *settings], check=True)
        subprocess.run(['cmake', '--build', out, '--parallel', '2'], check=True)
        executable, = out.glob('*-run')
        for arguments in commands(row, models):
            subprocess.run([executable, *arguments], check=True)


if __name__ == '__main__':
    main()
