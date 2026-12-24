#!/usr/bin/env python3
"""Regenerate signed Feynman references for the massive inverse annihilation channels."""
from itertools import permutations
import argparse
from pathlib import Path
import sys

CHECKS = Path(__file__).resolve().parents[2]/'checks'
sys.path.insert(0, str(CHECKS/'quark-pair-reference'))
import crossings


def generate(folder, output):
    quarks = crossings.s
    leptons = quarks.full
    for name in ('charged-pair-full-reference','quark-pair-reference'):
        (output/name).mkdir(parents=True,exist_ok=False)
    # Supply the inverse flavors before constructing any spinors or tensors.
    leptons.channels = [(b,a) for a,b in leptons.channels if b in 'eml']
    quarks.families = [(b,a) for a,b in quarks.families]
    partners = [(b,a) for a,b in crossings.families['partners']]
    if tuple(map(len, (leptons.channels,quarks.families,partners))) != (3,12,3):
        raise ValueError('Incomplete inverse reference grid')
    leptons.generate(folder, output/'charged-pair-full-reference')
    quarks.verify_colors()
    quarks.generate(folder, output/'quark-pair-reference')
    crossings.families['partners'] = partners
    crossings.generate(folder, output/'quark-pair-reference', 'partners')
    # Both particle labels are now the lower member of their doublet.
    crossings.families['charged'] = list(permutations('dsb',2))
    crossings.generate(folder, output/'quark-pair-reference', 'charged')


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('libraries',type=Path)
    p.add_argument('output',type=Path)
    args = p.parse_args()
    generate(args.libraries.resolve(), args.output)
