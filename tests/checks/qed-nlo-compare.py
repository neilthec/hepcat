#!/usr/bin/env python3
"""Compare the six integrated one-flavor QED rates. All four input files are required."""
import argparse
import csv
import math
from pathlib import Path
import sys

CHARGED = ('aaeE', 'eEaa', 'eaea', 'eeee', 'eEeE')


def estimates(path, sep, mg=False):
    values = {}
    with path.open() as f:
        for row in csv.DictReader(f, delimiter=sep):
            if mg and row['sample'] != 'combined':
                continue
            key = row['channel' if mg else 'process']
            if key in values:
                raise ValueError('Duplicate result for ' + key)
            central = float(row['total_pb'])
            error = float(row['mc_error_pb' if mg else 'stat_error_pb'])
            if not mg:
                parts = float(row['two_body_pb']) + float(row['real_pb'])
                combined = math.hypot(float(row['two_body_error_pb']), float(row['real_error_pb']))
                if not (math.isclose(central, parts) and math.isclose(error, combined)):
                    raise ValueError('Check contributions for ' + key)
                if key == 'aaaa' and float(row['real_pb']) != 0:
                    raise ValueError('Unexpected real contribution for four photons')
            values[key] = (central, error)
    return values


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('madevent', type=Path, help='HEPCAT rates.csv')
    p.add_argument('calchep', type=Path, help='HEPCAT results.tsv')
    p.add_argument('madfks', type=Path, help='Independent cross_sections.csv')
    p.add_argument('madloop', type=Path, help='Independent light.dat')
    args = p.parse_args()
    me = estimates(args.madevent, ',')
    ch = estimates(args.calchep, '\t')
    mg = estimates(args.madfks, ',', True)
    raw = args.madloop.read_text().splitlines()[0].split()
    mg['aaaa'] = float(raw[9]), float(raw[1])

    w = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    w.writerow(['process', 'order', 'ME_pb', 'ME_err', 'CH_pb', 'CH_err', 'MG_pb', 'MG_err',
                'ME_vs_MG', 'CH_vs_MG', 'ME_vs_CH'])
    largest = 0
    for key in (*CHARGED, 'aaaa'):
        a, b, c = me[key], ch[key], mg[key]
        for x, e in (a, b, c):
            if not (math.isfinite(x) and math.isfinite(e) and x > 0 and e > 0):
                raise ValueError('Invalid cross section or error for ' + key)
        pulls = [(u-v)/math.hypot(du,dv) for (u,du),(v,dv) in ((a,c),(b,c),(a,b))]
        largest = max(largest, *map(abs, pulls))
        w.writerow([key, 'leading-loop' if key=='aaaa' else 'NLO', *a, *b, *c, *pulls])
    if largest > 5:
        raise SystemExit('Discrepancy exceeds five combined Monte Carlo errors. Investigate before use.')


if __name__ == '__main__':
    main()
