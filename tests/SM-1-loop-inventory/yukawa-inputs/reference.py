#!/usr/bin/env python3
"""Reproduce the model-1 Yukawa inputs independently with CRunDec."""

import argparse
import csv
from math import isclose, pi, sqrt
from pathlib import Path
import sys

import rundec

HERE = Path(__file__).resolve().parent
COLUMNS = ['scale_GeV', 'alpha_s', *(q + '_GeV' for q in 'udscbt')]


def inputs():
    # Parse the reference scales directly. No HEPCAT implementation or
    # matrix elements are loaded by this test.
    model = HERE.parents[2] / 'models/vars1.mdl'
    fields = {'GG', 'MW', 'SW', 'Mu', 'Md', 'Ms', 'McMc', 'MbMb', 'Mtp'}
    values = {}
    for line in model.read_text().splitlines():
        key, _, rest = line.partition('|')
        key = key.strip()
        if key in fields:
            if key in values:
                raise ValueError('Duplicate model input ' + key)
            values[key] = float(rest.split('|')[0])
    if values.keys() != fields:
        raise ValueError('Missing model inputs ' + repr(fields - values.keys()))
    return values


def benchmark():
    p = inputs()
    mz = p['MW']/sqrt(1 - p['SW']**2)
    az = p['GG']**2/(4*pi)
    mc, mb, mt = p['McMc'], p['MbMb'], p['Mtp']
    if not (1 < mc < 2 < mb < mz < mt < 250 and 0 < az < .2):
        raise ValueError('The benchmark assumes the model-1 scale hierarchy')

    rd = rundec.CRunDec()
    # Match at the heavy thresholds with continuous alpha_s and light
    # masses. The last argument in each CRunDec call selects one loop.
    ab = rd.AlphasExact(az, mz, mb, 5, 1)
    at = rd.AlphasExact(az, mz, mt, 5, 1)
    ac = rd.AlphasExact(ab, mb, mc, 4, 1)
    a2 = rd.AlphasExact(ab, mb, 2., 4, 1)
    if not (0 < at < az < ab < a2 < ac < .5):
        raise ValueError('Out-of-range coupling in the benchmark')
    at_bottom = [rd.mMS2mMS(p[name], a2, ab, 4, 1) for name in ('Mu','Md','Ms')]
    at_bottom.extend([rd.mMS2mMS(mc, ac, ab, 4, 1), mb])
    at_top = [rd.mMS2mMS(m, ab, at, 5, 1) for m in at_bottom]
    at_top.append(rd.mOS2mMS(mt, None, at, mt, 6, 1))
    for scale in (250., 500., 1000.):
        alpha = rd.AlphasExact(at, mt, scale, 6, 1)
        yield [scale, alpha, *(rd.mMS2mMS(m, at, alpha, 6, 1) for m in at_top)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', type=Path, metavar='TSV',
                        help='Compare an existing table to CRunDec instead of printing a new one')
    args = parser.parse_args()
    rows = list(benchmark())
    if args.check is None:
        out = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
        out.writerow(COLUMNS)
        out.writerows(rows)
        return
    with args.check.open() as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        if reader.fieldnames != COLUMNS:
            raise ValueError('Unexpected reference columns')
        given = list(reader)
    if len(given) != len(rows):
        raise ValueError('Unexpected number of scales')
    peak = 0.
    for row, record in zip(rows, given):
        if None in record or float(record['scale_GeV']) != row[0]:
            raise ValueError('Mismatched input scale or extra data')
        for key, value in zip(COLUMNS[1:], row[1:]):
            candidate = float(record[key])
            if not isclose(candidate, value, rel_tol=5.e-9):
                raise ValueError(f'{key} at {row[0]} GeV differs from CRunDec')
            peak = max(peak, abs(candidate/value - 1))
    print(f'CRunDec checked three scales and six masses. Peak relative difference {peak:.3g}')


if __name__ == '__main__':
    main()
