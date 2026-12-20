#!/usr/bin/env python3
"""Combine independent MadLoop projections with on-shell counterterms."""
import csv
from math import isfinite
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parent/'ew-pair-weak-reference'


def rows(file):
    with Path(file).open() as stream:
        for record in csv.DictReader(stream):
            data = {k: float(x) if k not in ('sector', 'channel') else x
                    for k, x in record.items()}
            if any(not isfinite(x) for x in data.values() if isinstance(x, float)):
                raise ValueError(f'Invalid result in {file}')
            yield data


def index(row):
    return (row['channel'], row['energy'], row['costheta'])


def combine(file, counterterms, fixed):
    spins = ('h1', 'h2', 'h3', 'h4') if file=='helicity' else ()
    count = 80 if spins else 105
    seen = set()
    result = {}
    with Path(file+'.csv').open('w') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(['channel', 'energy', 'costheta', 'mu', *spins, 'born',
                         'double_pole', 'single_pole', 'finite', 'imaginary', 'imaginary_matched'])
        for r in rows('raw-'+file+'.csv'):
            k = index(r)
            h = tuple(int(r[t]) for t in spins)
            if (k, h) in seen or any(abs(x)!=1 for x in h):
                raise ValueError('Invalid or repeated row')
            seen.add((k, h))
            c = fixed[k, h] if h else counterterms[k]
            pole = r['single_pole']+c['ct_uv']
            born = counterterms[k]['born']
            if max(abs(c['born']-r['born']), abs(r['double_pole']), abs(pole)) > 1.e-12*born:
                raise ValueError(f'Born or pole mismatch {k}, {h}, {pole}')
            real = r['with_r2'] - c['qed_local'] + c['ct_finite']
            imag = r['imaginary'] + c['absorptive_f'] - c['absorptive_u']
            parts = [r['born'], r['double_pole'], pole, real, r['imaginary'], imag]
            writer.writerow([*k, r['mu'], *h, *parts])
            old = result.setdefault(k, [0.]*len(parts))
            for j, x in enumerate(parts):
                old[j] += x/4 if h else x
        if len(seen) != count:
            raise ValueError('Unexpected '+file+' row count')
    return result


def run():
    ct = {index(r):r for r in rows(REFERENCE/'feynman.csv')}
    fixed = {(index(r), tuple(int(r[h]) for h in ('h1','h2','h3','h4'))):r
             for r in rows(REFERENCE/'feynman-helicity.csv')}
    if len(ct) != 105 or len(fixed) != 80:
        raise ValueError('Incomplete external counterterms')
    averaged = combine('averaged', ct, fixed)
    helicity = combine('helicity', ct, fixed)
    worst = max(abs(x-y)/averaged[k][0] for k, parts in helicity.items()
                for x, y in zip(averaged[k], parts))
    if worst > 1.e-12:
        raise ValueError('Mismatch of the spin sum')
    print('Worst spin-sum residual / Born', worst)
    print('Worst single-pole residual / Born', max(abs(parts[2])/parts[0]
                                                for parts in averaged.values()))


if __name__ == '__main__':
    run()
