#!/usr/bin/env python3
"""Check independent W pair validation tables without calling production code."""
import argparse
import csv
from itertools import product
from math import acosh, pi, sqrt, tanh
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
checks = here.parent


def key(r, spins=True):
    h = tuple(int(r[f'h{i}']) for i in range(1, 5)) if spins else ()
    return (r['beam'], float(r['energy']), float(r['cosine']), *h)


def read(path):
    out = {}
    with path.open() as data:
        for r in csv.DictReader(data):
            k = key(r)
            if k in out:
                raise ValueError(f"Repeated spin configuration in {path} at {k}")
            out[k] = {j: float(v) for j, v in r.items() if j != 'beam'}
    if len(out) != 648:
        raise ValueError(f"Unexpected number of spin configurations in {path}")
    return out


def bound(tag, values):
    x, k = max((float(abs(v)), k) for k, v in values.items())
    print(tag, len(values), 'maximum', x, 'at', k)
    if x > 1.e-10 or not np.isfinite(list(values.values())).all():
        raise ValueError(f"Failed {tag}")


def check_poles(tables):
    models = checks.parents[1] / 'models'
    with (models / 'vars1.mdl').open() as data:
        rows = (r.split('|') for r in list(data)[3:] if '|' in r)
        model = {k.strip(): float(x) for k, x, *_ in rows if k.strip() in ('EE', 'MW', 'Me')}
    factor = model['EE']**2 / (8*pi**2)
    W = model['MW']

    def pair(x, timelike=False):
        chi = acosh(x)
        return (chi - 1j*pi*timelike)/tanh(chi)

    UV, IR = {}, {}
    for k, box in tables[0].items():
        beam, energy, cosine = k[:3]
        m = model['Me'] if beam == 'e' else 35.
        E = energy/2
        d = cosine*sqrt((E**2-W**2)*(E**2-m**2))
        soft = (pair(2*E**2/m**2-1, True) + pair(2*E**2/W**2-1, True) - 2
                + 2*(pair((E**2-d)/(m*W)) - pair((E**2+d)/(m*W))))
        UV[k] = 0.
        IR[k] = -factor*soft*box['born']
        for t in tables:
            for name, v in t[k].items():
                if 'dual' in name:
                    continue
                if name.endswith('_uv'):
                    UV[k] += v
                if name.endswith(('_ir', '_ir_re')):
                    IR[k] += v
                if name.endswith('_ir_im'):
                    IR[k] += 1j*v
    bound('UV', UV)
    bound('IR minus soft factor times Born', IR)


def check_mg(path, sectors, table):
    # All Born amplitudes are real on this grid. The final W polarizations
    # are summed. Only the two incident spins are averaged.
    cols = ('born', 'double_pole', 'single_pole', 'finite', 'imaginary', 'imag_single_pole')
    fixed, average = {}, {}
    for s, (k, r) in product(sectors, table.items()):
        b = r['born']
        uv, re, im, ir, phase = (r[s+'_dual_'+j] for j in ('uv', 're', 'im', 'ir_re', 'ir_im'))
        value = np.array([b*b, 0., 2*b*(uv+ir), 2*b*re, 2*b*im, 2*b*phase])
        fixed[s, k] = value
        base = (s, k[:3])
        average[base] = average.get(base, 0.) + value/4
    for name, data in [('helicity', fixed), ('averaged', average)]:
        result = {}
        with (path / (name+'.csv')).open() as source:
            for row in csv.DictReader(source):
                s, k = row['sector'], key(row, name == 'helicity')
                if (s, k) in result:
                    raise ValueError(f"Repeated MadLoop configuration {s}, {k}")
                mg = np.array([float(row[j]) for j in cols])
                norm = average[s, k[:3]][0]
                delta = (data[s, k] - mg)/norm
                result[s, k] = np.max(np.abs([delta[0], delta[1], delta[2]+1j*delta[5],
                                               delta[3]+1j*delta[4]]))
        if result.keys() != data.keys():
            raise ValueError(f"Incomplete MadLoop table in {path}")
        bound(path.name+' '+name+' normalized by averaged Born', result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--box', type=Path, default=here / 'reference.csv')
    parser.add_argument('--routed', type=Path)
    parser.add_argument('--madloop', type=Path, default=checks / 'ew-ww-box-madloop')
    args = parser.parse_args()
    box = read(args.box)
    if args.routed:
        alt = read(args.routed)
        bound('routing', {(k, j): v - alt[k][j] for k, row in box.items() for j, v in row.items()})
    names = ('current-reference', 'neutral-reference', 'neutral-shifts', 'outgoing-reference')
    other = [read(checks / ('ew-ww-'+n) / 'reference.csv') for n in names]
    check_poles([box, *other])
    check_mg(checks / 'ew-ww-outgoing-madloop', ['photon', 'weak', 'mixed', 'pair', 'single'], other[-1])
    check_mg(args.madloop, ['one', 'two', 'three', 'contact'], box)
