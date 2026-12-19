#!/usr/bin/env python3
"""Choose independent production samples from a pilot in each phase space."""
import argparse
import csv
import math
from pathlib import Path
import sys


def schedule(rows, percent):
    """Minimize sum of CPU times at a specified total variance.

    For a weight with pilot error e in t seconds, variance times cost
    is a = e^2 t. Minimization gives t_new proportional to sqrt(a).
    Retain pilot-level caution at small samples and sharp cuts.
    """
    if sorted(int(r['term']) for r in rows) != [2, 4, 5]:
        raise ValueError('Need one pilot each for 2, 4 and 5')
    for key in ('process','mass','roots','angle_cut','profile','inverse_alpha'):
        if len({r[key] for r in rows}) != 1:
            raise ValueError(f"Pilots differ in {key}")
    target = sum(float(r['rate_pb']) for r in rows)*percent/100
    if not math.isfinite(target) or target <= 0:
        raise ValueError('Need a positive target and pilot total')
    errors = [float(r['error_pb']) for r in rows]
    times = [float(r['cpu_s']) for r in rows]
    if not all(math.isfinite(x) and x>0 for x in errors + times):
        raise ValueError('Invalid errors or timings')
    shares = [e*math.sqrt(t) for e,t in zip(errors,times)]
    for r,e,share in zip(rows,errors,shares):
        mode = int(r['term'])
        n = int(r['evaluations'])
        if n < 1:
            raise ValueError('Need measured evaluation counts')
        # Limit the first extrapolation to a factor four upwards.
        raw = min(4*n, math.ceil(n*(e/target)**2*sum(shares)/share))
        count = max({2:18000,4:46000,5:128}[mode], raw)
        points = math.ceil(count/(14 if mode == 2 else 7))
        if mode == 5:
            calls = '1x1 '+str(2*math.ceil(count/8))+'x4'
        else:
            calls = str(math.ceil(count/24))+'x4 '+str(math.ceil(count/6))+'x5'
        yield mode, points, calls


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('files', type=Path, nargs='+', help='pilot terms.tsv files from one host')
    ap.add_argument('--percent', type=float, required=True)
    groups = {}
    args=ap.parse_args()
    for path in args.files:
        with path.open(newline='') as stream:
            for row in csv.DictReader(stream,delimiter='\t'):
                groups.setdefault(row['process'],[]).append(row)
    out=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    out.writerow(['process','term','target_pct','madevent_points_for_three_iterations','calchep_calls'])
    for l,rows in groups.items():
        for mode,points,calls in schedule(rows,args.percent):
            out.writerow([l,mode,args.percent,points,calls])


if __name__=='__main__':
    main()
