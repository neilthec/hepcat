"""Deterministic seven-leg checks, with an optional extra radiated photon."""
import argparse
import csv
from math import sqrt
import sys

from setup import seven
from verify import point


def acceptance(legs, p):
    """Apply the multipair charged-particle angular cut used for the rates."""
    if len(legs) - legs.count("a") < 4:
        return True
    return all(abs(k[3]) < .8*sqrt(sum(v*v for v in k[1:]))
               for t,k in zip(legs[2:],p[2:]) if t != 'a')


def seeds(legs, start, count, accepted_only):
    if count < 1:
        raise ValueError('Count must be positive')
    while count:
        if not accepted_only or acceptance(legs, point(legs,start)):
            yield start
            count -= 1
        start += 1


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('legs',nargs='*')
    a.add_argument('--start',type=int,default=1001)
    a.add_argument('--count',type=int,default=5)
    a.add_argument('--accepted-only',action='store_true')
    a.add_argument('--real',action='store_true')
    args = a.parse_args()
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['process','seed','roots'] + [
        'p'+str(i)+c for i in range(1,9 if args.real else 8) for c in 'Exyz'])
    for legs in args.legs or seven:
        if legs not in seven:
            a.error(legs)
        if args.real and set(legs)=={'a'}:
            continue
        for seed in seeds(legs,args.start,args.count,args.accepted_only):
            p = point(legs+'a' if args.real else legs,seed)
            out.writerow([legs,seed,p[0][0]+p[1][0]]+[x for k in p for x in k])
