#!/usr/bin/env python3
"""Run the massive MadLoop interference and its independent on-shell shifts
at stratified random angles. The gluon jet test below consumes averaged.csv.
Invoke in an empty scratch directory, with an absolute MG and UFO path.
"""
import argparse
import random
from pathlib import Path

import four_gluons


def grid(energy, cut, count, seed):
    if not (energy > 0 and 0 < cut < 1 and count >= 2):
        raise ValueError("Need positive energy, an interior cut and at least two points")
    # Even differential cross section. Use one independent random
    # point per stratum, in c/(1-c), to sample the forward enhancement.
    rng = random.Random(seed)
    for i in range(count):
        r = (i+rng.random()) * cut/((1-cut)*count)
        yield energy, r/(1+r)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mg", type=Path)
    p.add_argument("ufo", type=Path)
    p.add_argument("--energy", type=float, default=500.)
    p.add_argument("--cut", type=float, default=.8)
    p.add_argument("--count", type=int, default=32)
    p.add_argument("--seed", type=int, default=27364)
    reuse = p.add_mutually_exclusive_group()
    reuse.add_argument("--reuse", action="store_true")
    reuse.add_argument("--replay", action="store_true")
    args = p.parse_args()
    four_gluons.POINTS = tuple(grid(args.energy, args.cut, args.count, args.seed))
    four_gluons.run(args)
