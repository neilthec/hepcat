#!/usr/bin/env python3
"""Integrated MadLoop Born and virtual terms for a neutrino beam pair."""
import argparse
import csv
from math import cos, fsum, isfinite, log, pi, sin
from pathlib import Path
import re
import subprocess
import sys

from numpy.polynomial.legendre import leggauss

sys.dont_write_bytecode = True
import four

ENERGY = 200.
CHANNELS = {'nm': 0, 'm': -1, 'u': 2/3, 'd': -1/3, 'b': -1/3}


def compile_probe(name):
    # Select CutTools, set the parameter card and check the 16 spin rows
    # before replacing the one-angle probe by an unpolarized integration.
    group = 'extra' if name == 'b' else 'four'
    folder = four.compile_probe(group, name)
    four.validate(four.sample(folder, name, ENERGY, .3), group)
    source = (folder/'loop_matrix.f').read_text()
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES', source)[1]
    driver = Path(__file__).with_name('rates.f').read_text().replace('@PREFIX@', prefix)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'-rates.build').open('w') as log:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    return folder


def integral(folder, name, order):
    # Map the unit interval v to cos(theta) = 1-2 sin^2(pi v/2).
    # The sine in the measure suppresses the two endpoints.
    nodes, weights = leggauss(order)
    theta = [.5*pi*(1+z) for z in nodes]
    angles = [cos(t) for t in theta]
    data = [f'{order} {ENERGY}'] + [str(c) for c in angles]
    run = subprocess.run(['./check'], cwd=folder, input='\n'.join(data)+'\n', text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f'{name}-{order}.raw').write_text(run.stdout)
    run.check_returncode()
    rows = [line for line in run.stdout.splitlines() if line.startswith('ANGLE')]
    if len(rows) != order:
        raise ValueError(name+' incomplete angle sweep')
    terms = []
    for line, x, t, w in zip(rows, angles, theta, weights):
        c, mu, b, f, p, d, status = map(float, line.split()[1:])
        if c != x or mu != four.MZ or status != 120 or not all(map(isfinite, (b, f, p, d))):
            raise ValueError(name+' malformed MadLoop result '+line)
        # The four in this expression removes the native initial spin
        # average. The physical beams each have just one spin state.
        factor = 4/(32*pi*ENERGY**2)*w*.5*pi*sin(t)
        terms.append([factor*v for v in (b, d, p, f)])
    born, double, single, finite = [fsum(column) for column in zip(*terms)]
    real = radiation(name, born, double, single)
    return [name, ENERGY, four.MZ, order, born, double, single, finite, real, born+finite+real]


def radiation(name, born, double, single):
    # Gehrmann-De Ridder, Gehrmann, Glover, hep-ph/0505111, Eq. (5.6).
    # Convert the integrated antenna into MadLoop's common factor.
    a = born*CHANNELS[name]**2/(2*pi*four.AINV)
    ell = log((four.MZ/ENERGY)**2)
    antenna = [1., 1.5, 19/4-7*pi*pi/12]
    r2 = 2*a*antenna[0]
    r1 = 2*a*(antenna[1]+ell*antenna[0])
    r0 = 2*a*(antenna[2]+ell*antenna[1]+(.5*ell**2+pi*pi/12)*antenna[0])
    if max(abs(double+r2),abs(single+r1)) > 1.e-11*born:
        raise ValueError(name+' unbalanced IR poles')
    return r0


def tree(name):
    # Analytic integral in four dimensions of the two chiral spin sums.
    # Each (1 +/- cos(theta))^2 integrates to 8/3.
    nc, t3 = {'nm': (1, .5), 'm': (1, -.5), 'u': (3, .5),
              'd': (3, -.5), 'b': (3, -.5)}[name]
    sw2 = 1-(four.MW/four.MZ)**2
    g2 = 4*pi/(four.AINV*sw2*(1-sw2))
    coupling = .5*g2/(ENERGY**2-four.MZ**2)
    qr = CHANNELS[name]*sw2
    return nc*ENERGY**2*coupling**2*((t3-qr)**2+qr**2)/(12*pi)


def compare(rows):
    first, second = rows
    expected = tree(first[0])
    for row in rows:
        if abs(row[4]-expected) > 1.e-11*expected:
            raise ValueError('Unexpected angular Born normalization')
    if abs(second[7]-first[7]) > 1.e-7*expected:
        raise ValueError('Angular integration did not converge')


def scan():
    rows = []
    for name in CHANNELS:
        folder = compile_probe(name)
        for order in (24, 48):
            row = integral(folder, name, order)
            print(row, flush=True)
            rows.append(row)
        compare(rows[-2:])
    with Path('rates.csv').open('w') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow('channel energy mu order born double_pole single_pole finite real_finite inclusive'.split())
        writer.writerows(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    parser.add_argument('--reuse', action='store_true')
    args = parser.parse_args()
    if not args.reuse:
        four.prepare(args.mg.resolve(), args.ufo.resolve())
    for group in ('four', 'extra'):
        if not args.reuse:
            four.export(group, four.GROUPS[group])
        four.check_export(group)
    scan()
