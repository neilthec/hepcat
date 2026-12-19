#!/usr/bin/env python3
"""Isolated flux, mass, sign and phase-space checks for both integrations."""
import argparse
import csv
import math
from pathlib import Path
from functools import lru_cache
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from channels import SEVEN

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


@lru_cache(maxsize=None)
def expected(legs, term, energy):
    if term == 2:
        legs += 'a'
    m = [float(c != 'a') for c in legs]
    flux = 2*math.sqrt((energy**2-(m[0]+m[1])**2)*(energy**2-(m[0]-m[1])**2))
    return (-1 if term == 5 else 1)*389379365.6*volume(energy, m[2:])/flux


def accepted_fraction(legs, term):
    """Massless test only. The last photon is tagged only in term 2."""
    n = len(legs)-2
    if term == 2:
        return 1/(n+1)
    # With x=2E/W, a photon is unresolved for x<c. Integrating one
    # such photon leaves a massless n-1 body volume ∝ (1-x)^(n-3).
    # For two unresolved photons the remaining power is at most one,
    # so the angle average gives 1-x-y+xy/2. Three leave a constant.
    # Four unresolved photons are kinematically impossible for n<=5.
    c = .2
    a, b = c*c/2, c**3/3
    if n == 3:
        return 1-3*2*a
    if n == 4:
        return 1-4*6*(a-b)+6*12*a*a
    if n == 5:
        return 1-5*12*(a-2*b+c**4/4)+10*72*(a*a-2*a*b+b*b/2)-10*144*a**3
    raise ValueError('Resolved-photon fixture requires three to five photons')


def verify(folder, processes, terms, photon_cuts=False):
    rows = list(csv.DictReader((folder/'terms.tsv').open(), delimiter='\t'))
    pairs = {(p, t) for p in processes for t in terms}
    if len(rows) != len(pairs) or {(r['process'], int(r['term'])) for r in rows} != pairs:
        raise ValueError("Not all test processes completed")
    for row in rows:
        process, term = row['process'], int(row['term'])
        ref = expected(process, term, float(row['roots']))
        if photon_cuts:
            ref *= accepted_fraction(process, term)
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
    parser.add_argument('--seven-only', action='store_true',
                        help='Only check the seven-leg and eight-leg workers')
    parser.add_argument('--massless-phase-space', action='store_true',
                        help='Check the optional MadEvent massless map and corresponding CalcHEP rates')
    parser.add_argument('--photon-cuts', action='store_true',
                        help='Test the resolved photon cuts and the last-photon sector separately')
    args = parser.parse_args()
    processes = [p for p in SEVEN if p.strip('a')]
    if not args.seven_only:
        processes = ['eEaaa', 'eaeeE', 'eEaaaa', 'eeeeeE'] + processes
    if args.massless_phase_space or args.photon_cuts:
        processes = [p for p in processes if not p[2:].strip('a')]
    output = args.output.resolve()
    output.mkdir(parents=True)
    lib = output / ('test.dylib' if sys.platform == 'darwin' else 'test.so')
    subprocess.run([os.environ.get('CXX', 'c++'), '-O2', '-std=c++17', '-shared',
                    '-fPIC', *(['-DHEPCAT_TEST_PHOTON_CUTS'] if args.photon_cuts else []),
                    HERE/'test-provider.cpp', '-o', lib], check=True)
    for engine, option, root in [('madevent', '--madgraph', args.madgraph),
                                 ('calchep', '--calchep', args.calchep)]:
        base = [sys.executable, HERE.parent/engine/'run.py', option, root,
                '--library', lib, '--process', *processes,
                '--quick', '--seed', '8297']
        if args.massless_phase_space and engine == 'madevent':
            base.append('--massless-phase-space')
        cache = output/engine
        # A small training grid can miss much of the tagged sector when
        # the extra photon is the first one emitted by the CalcHEP map.
        normal = list(base)
        if args.photon_cuts and engine == 'calchep':
            normal.remove('--quick')
            normal.extend(['--calls', '12000x4 48000x5'])
        subprocess.run(normal + ['--output', cache, '--terms', '4', '2'], check=True)
        verify(cache, processes, [4, 2], args.photon_cuts)
        pilot = output/(engine+'-signed')
        subprocess.run(base + ['--output', pilot, '--host-cache', cache,
                               '--terms', '5'], check=True)
        verify(pilot, processes, [5], args.photon_cuts)


if __name__ == '__main__':
    main()
