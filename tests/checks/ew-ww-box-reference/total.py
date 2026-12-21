#!/usr/bin/env python3
"""Sum signed, renormalized W pair reference amplitudes before interference."""
import argparse
import csv
from math import fsum, isfinite
from pathlib import Path

from verify import check_poles, checks, read

# Each row lists one input and the columns to add to the amplitude.
# The closed table already includes all its on-shell subtractions.
groups = {
    'current-reference': ('fermion_full', 'charged_full', 'neutral_full', 'scalar_full',
                          'self_full', 'photon_full', 'external'),
    'neutral-reference': ('fermion_full', 'boson_full', 'photon_full'),
    'neutral-shifts': ('bosonic', 'external'),
    'outgoing-reference': ('photon_full', 'weak_full', 'mixed_full', 'pair_full', 'single_full'),
    'box-reference': ('one_full', 'two_full', 'three_full', 'contact_full'),
}
columns = ('born', 'uv', 'ir_re', 'ir_im', 're', 'im')


def amplitudes():
    closed = read(checks / 'ew-ww-reference' / 'reference.csv')
    tables = {name: read(checks / ('ew-ww-' + name) / 'reference.csv') for name in groups}
    result = {}
    for key, row in closed.items():
        if abs(row['uv_im']) > 1.e-14 or not isfinite(row['uv_im']):
            raise ValueError(f"Imaginary ultraviolet pole at {key}")
        coeff = {'uv': [row['uv_re']], 're': [row['total_re']], 'im': [row['total_im']],
                 'ir_re': [], 'ir_im': []}
        for name, table in tables.items():
            r = table[key]
            # The shift table varies only photon, Z and Higgs exchange.
            born = (row['born_neutral'] + row['born_scalar']
                    if name == 'neutral-shifts' else row['born'])
            if not abs(r['born'] - born) < 1.e-12:
                raise ValueError(f"Inconsistent Born amplitudes for {name} at {key}")
            for part in groups[name]:
                for c in ('uv', 're', 'im'):
                    coeff[c].append(r[part + '_' + c])
                if name in ('box-reference', 'outgoing-reference') or (
                        name == 'neutral-reference' and part == 'photon_full'):
                    for c in ('ir_re', 'ir_im'):
                        coeff[c].append(r[part + '_' + c])
                elif name == 'neutral-shifts' or (
                        name == 'current-reference' and part in ('photon_full', 'external')):
                    coeff['ir_re'].append(r[part + '_ir'])
        result[key] = {'born': row['born'], **{c: fsum(v) for c, v in coeff.items()}}
        if not all(map(isfinite, result[key].values())):
            raise ArithmeticError(f"Non-finite coefficient at {key}")
    check_poles([{k: {'born': r['born'], 'total_uv': r['uv'], 'total_ir_re': r['ir_re'],
                      'total_ir_im': r['ir_im']} for k, r in result.items()}])
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    data = amplitudes()
    with args.output.open('w') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['beam', 'energy', 'cosine', 'h1', 'h2', 'h3', 'h4', *columns])
        for (beam, energy, *rest), row in data.items():
            writer.writerow([beam, int(energy), *rest, *(row[c] for c in columns)])
