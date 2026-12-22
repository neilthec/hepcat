#!/usr/bin/env python3
"""Inventory negative powers before symbolic printing, one process at a time."""
import argparse
import csv
from pathlib import Path
import runpy
import subprocess
import sys

here = Path(__file__).resolve().parent
catalog = runpy.run_path(str(here / 'audit-exports.py'))
samples = catalog['samples']
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('driver', type=Path)
parser.add_argument('--legs', type=int, choices=[2, 3, 4])
parser.add_argument('--sector', choices=['one-pair', 'two-pairs', 'bosons'])
args = parser.parse_args()
driver = args.driver.resolve()
count = total = 0
rows = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
rows.writerow(['family', 'selector', 'exponent', 'base', 'incoming_order'])
for family, key in samples([args.legs] if args.legs else [2, 3, 4], args.sector):
    order = catalog['four_point_orders'](driver, family)[key] if len(family.split()) == 4 else ''
    output = subprocess.check_output([driver, 'models', 'sm', key, 'denominators'],
                                     cwd=here.parents[1], text=True, timeout=360)
    count += 1
    if not output:
        rows.writerow([family, key, '', '', order])
    for line in output.splitlines():
        exponent, base = line.split('\t')
        rows.writerow([family, key, exponent, base, order])
        total += 1
if not count:
    raise ValueError('No examples selected')
print(f'{count} symbolic examples, {total} distinct powers across their graphs.', file=sys.stderr)
