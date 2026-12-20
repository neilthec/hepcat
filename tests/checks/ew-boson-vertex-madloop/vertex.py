#!/usr/bin/env python3
"""Two-boson weak vertex triangle checks with unrenormalized MadLoop."""
import argparse
import csv
from math import log
import os
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-weak-box-madloop'))
import boxes
import imaginary


def generate(name, sector, field):
    particles, _, partner = boxes.FINAL[field]
    # MG supplies absolute PDGs for internal lines. Filter the central
    # exchange separately, leaving all four Born terms untouched.
    if sector == 'neutral':
        left, right = 11, {'t': 6, 'b': 5, 'm': 13}[field]
        pair = '(loop_pdgs.count(23)+loop_pdgs.count(25)==2)'
    else:
        left, right = 12, partner
        pair = '(loop_pdgs.count(24)==2)'
    mask = ('(n==3)*(struct_pdgs.count(250)==0)*'+pair+
            f'*((loop_pdgs.count({left})==1)+(loop_pdgs.count({right})==1))')
    boxes.physical.pair.generate(name, ['import model WeakBoxes-full',
        f'generate e- e+ > {particles} [virt=QED] --loop_filter={mask}'])
    print(name, 'generated', flush=True)


def compile_probe(name, sector, field):
    count = 8 if sector == 'neutral' else 6
    expected = f'4 Born, {count} loops, 0 R2, 0 UV'
    if 'Contributing diagrams generated: '+expected not in Path(name+'.log').read_text():
        raise ValueError('Unexpected triangle counts for '+name)
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if not re.search(r'DATA IDEN/\s*4/', source) or not re.search(r'NCOMB\s*=\s*16\b', source):
        raise ValueError('Unexpected spin or color normalization')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.o').unlink(missing_ok=True)
    driver = (boxes.HERE/'virtual.f').read_text().replace('@MASS@', boxes.FINAL[field][1])
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as build:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True, stdout=build,
                           stderr=subprocess.STDOUT)
    imaginary.link_projection(name, folder)
    return folder


def sample(folder, params, mode, probe='check'):
    rows, spins = boxes.scan(folder, params, mode, probe)
    data = {(e, u): row for e, u, _, *row in rows}
    if len(data) != len(boxes.POINTS):
        raise ValueError('Duplicate averaged points')
    for h, row in spins.items():
        data[(500., .3, *h)] = row
    return data


def rows_for_field(name, sector, field, averaged, helicities):
    folder = compile_probe(name, sector, field)
    for beam in ('e', 'x') if field != 'm' else ('e',):
        params = boxes.physical.inputs()
        if beam == 'x':
            params['Me'] = params['yme'] = 35.
        mu = params['MU_R']
        raw = sample(folder, params, 4)
        imag = sample(folder, params, 4, 'check_imag')
        rev = sample(folder, params, 5)
        rev_imag = sample(folder, params, 5, 'check_imag')
        doubled = dict(params, MU_R=2*mu)
        scale = sample(folder, doubled, 4)
        scale_imag = sample(folder, doubled, 4, 'check_imag')
        errors = []
        for key, parts in sorted(raw.items()):
            e, u, *h = key
            born = raw[e, u][0]
            if imag[key][:-1] != parts[:-1]:
                raise ValueError('Projection changed tree or pole')
            # Columns are the tree square, double pole, single pole and finite
            # part. No IR divergence occurs for this selection of triangles.
            if sector == 'neutral' and abs(parts[2]) > 1.e-12*born:
                raise ValueError('Unexpected pole in neutral vertex')
            expected = [*parts[:-1], parts[-1] + log(4)*parts[2]]
            errors.append((abs(parts[1])/born,
                           max(abs(x-y) for x, y in zip(parts, rev[key]))/born,
                           abs(imag[key][-1]-rev_imag[key][-1])/born,
                           max(abs(x-y) for x, y in zip(expected, scale[key]))/born,
                           abs(imag[key][-1]-scale_imag[key][-1])/born))
            writer = helicities if h else averaged
            writer.writerow([sector, beam+field, e, u, mu, *h, *parts, imag[key][-1]])
        worst = list(map(max, zip(*errors)))
        print(name, beam, 'double pole, reversals (Re, Im), scale (Re, Im) / Born',
              worst, flush=True)
        if max(worst) > 1.e-11:
            raise ValueError('Unstable result')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    parser.add_argument('--reuse', action='store_true')
    args = parser.parse_args()
    if not args.reuse:
        boxes.physical.pair.four.prepare(args.mg.resolve(), args.ufo.resolve())
        boxes.prepare()
    else:
        os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                          OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                          PYTHONDONTWRITEBYTECODE='1')
    with Path('averaged.csv').open('w') as out, Path('helicity.csv').open('w') as spin:
        averaged = csv.writer(out, lineterminator='\n')
        helicities = csv.writer(spin, lineterminator='\n')
        kinematics = 'sector channel energy costheta mu'.split()
        amplitudes = 'born double_pole single_pole finite imaginary'.split()
        averaged.writerow([*kinematics, *amplitudes])
        helicities.writerow([*kinematics, 'h1', 'h2', 'h3', 'h4', *amplitudes])
        for sector in boxes.SECTORS:
            for field in boxes.FINAL:
                name = 'dual'+sector+field
                if not args.reuse:
                    generate(name, sector, field)
                rows_for_field(name, sector, field, averaged, helicities)


if __name__ == '__main__':
    main()
