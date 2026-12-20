#!/usr/bin/env python3
"""Independent electroweak e- e+ > t t~ (+ photon) reference."""
import argparse
import csv
from itertools import islice
from math import fsum, isclose, isfinite, log, pi, sqrt
import os
from pathlib import Path
import re
import subprocess
import sys

from numpy.polynomial.legendre import leggauss

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'ew-pair-madloop'))
import pair

ENERGIES = (400., 500., 750.)


def export(mg, ufo):
    pair.four.prepare(mg.resolve(), ufo.resolve())
    pair.four.export('pair', {'et': pair.GROUPS['pair']['et']})
    pair.generate('real', ['import model loop_qcd_qed_sm-four',
                           'generate e- e+ > t t~ a'])


def rates():
    soft_limits = {}
    source = Path('pair.log').read_text()
    orders = re.findall(r'Chosen coupling orders configuration: (.*)', source)
    counts = re.findall(r'(\d+) Born, (\S+) loops, (\d+) R2, (\d+) UV', source)
    if len(orders) != 1 or 'QCD=0' not in orders[0] or counts != [('2', '121(+22)', '51', '20')]:
        raise ValueError('Unexpected electroweak content in pair.log')
    folder = pair.compile_rates('pair', 'et')
    with Path('rates.csv').open('w') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow('channel energy mu order born double_pole single_pole finite'.split())
        for energy in ENERGIES:
            for order in (32, 64):
                row = pair.integral(folder, 'et', order, energy)
                # The neutrino-beam driver multiplied all rates by four.
                # Retain the MadLoop initial spin average for charged beams.
                row[4:] = [v/4 for v in row[4:]]
                print(row, flush=True)
                out.writerow(row)
            # pair.integral stores the unmodified MadLoop output. Use
            # its 64 Born values to obtain each soft coefficient.
            lines = [line for line in Path('et-64.raw').read_text().splitlines()
                     if line.startswith('ANGLE')]
            soft_limits[energy] = soft(energy, lines)
    return soft_limits


def compile_real():
    folder, = Path('real/SubProcesses').glob('P*_emep_ttxa')
    source = (folder/'matrix.f').read_text()
    # Check which charged leg emits the photon before separating amplitudes.
    # In MG 3.8.1 this export has one color structure and two amplitudes
    # (gamma, Z) for each emitting leg, in order t, t~, e-, e+.
    calls = re.findall(r'CALL FFV1_[12]\(W\(1,(\d)\),W\(1,5\),|CALL FFV.*?,AMP\((\d)\)\)', source)
    labels = [leg or 'A'+idx for leg, idx in calls]
    if ('Process: e- e+ > t t~ a' not in source or 'NCOLOR=1)' not in source
            or 'NCOMB=32)' not in source or 'NGRAPHS=8)' not in source
            or labels != '3 A1 A2 4 A3 A4 1 A5 A6 2 A7 A8'.split()):
        raise ValueError('Unexpected MadGraph photon matrix structure')
    card = Path('real/Cards/param_card.dat')
    text = card.read_text()
    for key, value in dict(MW=pair.MW, MZ=pair.MZ, MH=pair.MH, MT=pair.MT,
                           ymt=pair.MT, aEWM1=pair.AINV).items():
        text = pair.four.card_value(text, key, value)
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    card.write_text(text)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text((HERE/'real.f').read_text().replace('@HALF@', '4'))
    with Path('real.build').open('w') as log:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    return folder


def evaluate(folder, points):
    data = ''.join(' '.join(map(str, x))+'\n' for x in points)
    run = subprocess.run(['./check'], cwd=folder, input=data, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
    rows = [line for line in run.stdout.splitlines() if line.startswith('RPHOTON')]
    if len(rows) != len(points):
        raise ValueError('Incomplete photon sweep')
    for x, line in zip(points, rows):
        values = tuple(map(float, line.split()[1:]))
        total, initial, final, mixed = values
        if (not all(map(isfinite, values)) or min(total, initial, final) <= 0
                or not isclose(total, fsum(values[1:]), rel_tol=2.e-12)
                or abs(mixed) > 2*sqrt(initial*final)*(1+1.e-13)):
            raise ValueError(f'Invalid radiation matrix element at {x}: {line}')
        yield values


def grid(energy, order, nphi, mi, mf):
    nodes, weights = leggauss(order)
    incident = sqrt(1-(2*mi/energy)**2)
    xmax = 1 - (2*mf/energy)**2
    for x, wx in zip(nodes, weights):
        r = .5+.4*x
        beta = sqrt(1-(1-xmax)/(1-r*xmax))
        measure = xmax**2*r*beta/(1024*pi**3*nphi*incident)
        for c, wc in zip(nodes, weights):
            for z, wz in zip(nodes, weights):
                weight = measure*(.4*wx)*wc*(.8*wz)
                for i in range(nphi):
                    yield (energy, r, c, .8*z, 2*pi*(i+.5)/nphi), weight


def hard(folder, energy, order, nphi, mi=0., mf=pair.MT):
    points = grid(energy, order, nphi, mi, mf)
    partial = []
    while batch := list(islice(points, 4096)):
        data, weights = zip(*batch)
        partial.append([fsum(x*w for x, w in zip(column, weights))
                        for column in zip(*evaluate(folder, data))])
    return [fsum(column) for column in zip(*partial)]


def soft(energy, born_lines):
    """Soft coefficients from the native differential Born cross section."""
    nodes, weights = leggauss(len(born_lines))
    beta = sqrt(1-(2*pair.MT/energy)**2)
    qin, qout = -1., 2/3
    born, weighted = [], []
    for line, u, wu in zip(born_lines, nodes, weights):
        angle, mu, b, *_ = map(float, line.split()[1:])
        if angle != u or mu != pair.MZ:
            raise ValueError('Angular integral mismatch')
        born.append(wu*b*beta/(32*pi*energy**2))
        weighted.append(born[-1]*log((1+beta*u)/(1-beta*u)))
    L = (1+beta**2)/(2*beta)*log((1+beta)/(1-beta))-1
    return (2*qout**2*L*fsum(born)/(pi*pair.AINV),
            -4*qin*qout*fsum(weighted)/(pi*pair.AINV))


def finite(folder, energy, order, h, nz=3, nphi=4):
    """Integrate the final and interference terms after soft subtraction."""
    nodes, weights = leggauss(order)
    beams, beam_weights = leggauss(nz)
    xmax = 1 - (2*pair.MT/energy)**2
    partial = []
    for x, wx in zip(nodes, weights):
        t = (1+x)/2
        r = 1-t*t
        beta = sqrt(1-(1-xmax)/(1-r*xmax))
        points, factors = [], []
        for c, wc in zip(nodes, weights):
            for z, wz in zip(beams, beam_weights):
                for k in range(nphi):
                    points.append((energy, r, c, z, 2*pi*(k+.5)/nphi))
                    factors.append(wc*wz/nphi)
        _, _, final, mixed = zip(*evaluate(folder, points))
        measure = xmax**2*r**2*beta/(1024*pi**3)
        partial.append([wx*t/r*(measure*fsum(a*w for a, w in zip(v, factors))-limit)
                        for v, limit in zip((final, mixed), h)])
    return [fsum(column) for column in zip(*partial)]


def sample_points():
    return [(e, r, c, z, phi) for e in ENERGIES
              for r in (.0001, .19, .45, .89)
              for c in (-.95, .35, .985)
              for z, phi in ((-.9999, 1.11), (-.66, .47), (.18, 2.37),
                             (.73, 5.24), (.9999, 3.61))]


def radiation(soft_limits):
    folder = compile_real()
    components = 'total isr fsr interference'.split()
    points = sample_points()
    with Path('real.csv').open('w') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow('channel energy r c z phi'.split()+components)
        for x, values in zip(points, evaluate(folder, points)):
            out.writerow(['et', *x, *values])
    with Path('hard.csv').open('w') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow('channel energy order nphi'.split()+components)
        for e in ENERGIES:
            for order in (12, 24):
                row = ['et', e, order, 8, *hard(folder, e, order, 8)]
                print(row, flush=True)
                out.writerow(row)
    with Path('subtracted.csv').open('w') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow('channel energy order nz nphi soft_fsr soft_interference '
                     'finite_fsr finite_interference'.split())
        for e in ENERGIES:
            h = soft_limits[e]
            for order in (24, 32):
                values = finite(folder, e, order, h)
                row = ['et', e, order, 3, 4, *h, *values]
                print(row, flush=True)
                out.writerow(row)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mg', type=Path)
    p.add_argument('ufo', type=Path)
    p.add_argument('--reuse', action='store_true', help='Reuse a previously generated export')
    args = p.parse_args()
    if args.reuse:
        os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                          OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    else:
        export(args.mg, args.ufo)
    radiation(rates())
