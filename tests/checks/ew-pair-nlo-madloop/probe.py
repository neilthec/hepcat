#!/usr/bin/env python3
"""MadLoop plus native R2 at angular quadrature nodes, before on-shell shifts."""
import argparse
import csv
import os
from pathlib import Path
import sys
import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'ew-pair-weak-madloop'))
import weak

boxes = weak.boxes
ENERGIES = (500., 400., 750.)
ORDERS = (16, 32, 64)


def prepare(mg, ufo):
    boxes.physical.pair.four.prepare(mg.resolve(), ufo.resolve())
    boxes.prepare()
    weak.rational()


def generate(field):
    name = 'rational'+field
    weak.generate(name, 'rational', field)
    return weak.compile_probe(name, 'rational', field)


def quadrature(n, warped):
    nodes, weights = np.polynomial.legendre.leggauss(n)
    for x, w in zip(nodes, weights):
        if warped:
            # Flatten both endpoints with a cubic approach to |z|=1.
            yield float(x*(15-10*x*x+3*x**4)/8), float(w*15*(1-x*x)**2/8)
        else:
            yield float(x), float(w)


def grid(warped=False):
    yield from ((e, u) for e in ENERGIES for u in (-.79, 0., .3, .79))
    for n in ORDERS:
        for u, _ in quadrature(n, warped):
            for e in ENERGIES:
                yield e, float(u)


def sample(field, folder, warped=False):
    boxes.POINTS = list(grid(warped))
    p = boxes.physical.inputs()
    tag = 'warped' if warped else 'linear'

    def scan(mode):
        rows, _ = boxes.scan(folder, p, mode)
        name = f"{folder.parents[1].name}-{p['Me']}-{p['MU_R']}-{mode}-check-500.0"
        Path(name+'.raw').replace(name+'-'+tag+'.raw')
        return rows

    rows = scan(4)
    reversed_rows = scan(5)
    worst = 0.
    file = ('warped-' if warped else 'raw-')+field+'.csv'
    with Path(file).open('w') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow('energy cosine mu born double_pole single_pole finite'.split())
        for row, rev in zip(rows, reversed_rows):
            scale = row[3]
            err = max(abs(x-y) for x, y in zip(row, rev))/scale
            worst = max(worst, err)
            writer.writerow(row)
    print(field, len(rows), 'probes, largest reversal / Born', worst, flush=True)
    if worst > 1.e-10:
        raise ArithmeticError('Inconsistent reduction in reversed order')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    parser.add_argument('--reuse', action='store_true')
    args = parser.parse_args()
    if not args.reuse:
        prepare(args.mg, args.ufo)
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1')
    for field in 'tbm':
        if args.reuse:
            folder, = Path('rational'+field,'SubProcesses').glob('P*_*')
        else:
            folder = generate(field)
        sample(field, folder)
        sample(field, folder, warped=True)
