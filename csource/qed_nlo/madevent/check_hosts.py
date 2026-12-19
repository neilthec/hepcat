#!/usr/bin/env python3
"""Isolated flux, mass, sign and phase-space checks for both integrations."""
import argparse
import csv
import math
from pathlib import Path
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PI = math.pi


def volume(energy, masses):
    """Integrate dΦ_n by splitting off the first particle at each step."""
    if not any(masses):
        n = len(masses)
        return energy**(2*n-4)/(2*(4*PI)**(2*n-3)*math.gamma(n)*math.gamma(n-1))
    if len(masses) == 2:
        a, b = masses
        return math.sqrt(max(0., (1-((a+b)/energy)**2)*(1-((a-b)/energy)**2)))/(8*PI)
    low = sum(masses[1:])**2
    high = (energy - masses[0])**2
    # Midpoint integration in an angle smooths the two thresholds.
    value = 0.
    steps = 48
    for i in range(steps):
        t = (i+.5)*PI/steps
        s = low + (high-low)*math.sin(t/2)**2
        part = volume(energy, (masses[0], math.sqrt(s)))
        value += math.sin(t)*part*volume(math.sqrt(s), masses[1:])
    return value*(high-low)/(4*steps)


def expected(legs, term, energy):
    if term == 2:
        legs += 'a'
    m = [float(c != 'a') for c in legs]
    flux = 2*math.sqrt((energy**2-(m[0]+m[1])**2)*(energy**2-(m[0]-m[1])**2))
    return (-1 if term == 5 else 1)*389379365.6*volume(energy, m[2:])/flux


def verify(folder, terms):
    rows = list(csv.DictReader((folder/'terms.tsv').open(), delimiter='\t'))
    if len(rows) != 4*len(terms):
        raise ValueError("Not all test processes completed")
    for row in rows:
        process, term = row['process'], int(row['term'])
        ref = expected(process, term, float(row['roots']))
        value, error = float(row['rate_pb']), float(row['error_pb'])
        if error <= 0 or not math.isfinite(error):
            raise ArithmeticError(f"No error estimate for {process} term {term}")
        deviation = (value-ref)/error
        print(f"{folder.name:14} {process:8} {term} {value:.7g} ± {error:.3g} pb, "
              f"expected {ref:.7g}, {deviation:+.2f} standard deviations")
        if not abs(deviation) < 6:
            raise ArithmeticError(f"Phase-space test failed for {process} term {term}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--calchep', required=True, type=Path)
    parser.add_argument('--madgraph', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True)
    lib = output / ('test.dylib' if sys.platform == 'darwin' else 'test.so')
    subprocess.run([os.environ.get('CXX', 'c++'), '-O2', '-std=c++17', '-shared',
                    '-fPIC', HERE/'test-provider.cpp', '-o', lib], check=True)
    for engine, option, root in [('madevent', '--madgraph', args.madgraph),
                                 ('calchep', '--calchep', args.calchep)]:
        base = [sys.executable, HERE.parent/engine/'run.py', option, root,
                '--library', lib, '--process', 'eEaaa', 'eaeeE', 'eEaaaa', 'eeeeeE',
                '--quick', '--seed', '8297']
        cache = output/engine
        subprocess.run(base + ['--output', cache, '--terms', '4', '2'], check=True)
        verify(cache, [4, 2])
        pilot = output/(engine+'-signed')
        subprocess.run(base + ['--output', pilot, '--host-cache', cache,
                               '--terms', '5'], check=True)
        verify(pilot, [5])


if __name__ == '__main__':
    main()
