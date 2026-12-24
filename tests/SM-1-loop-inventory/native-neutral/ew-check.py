#!/usr/bin/env python3
"""Compare each compiled EW insertion to a spin-by-spin variation in mpmath."""
from itertools import product
from math import isfinite, log, sqrt
from pathlib import Path
import argparse
import subprocess
import tempfile

from ew import SPINS, LEPTONS, QUARKS, BEAMS, independent_inputs, routine, weak_module

terms, physical = independent_inputs()


def check(folder, beam, q, weak=False, order="QED"):
    source = folder/'check.f'
    program = folder/'check'
    source.write_text("""      program check
      implicit none
      double precision p(0:3,4),v(2),b,mu2
      integer ierr
      do
        read(*,*,iostat=ierr) mu2, p
        if (ierr.lt.0) exit
        if (ierr.ne.0) error stop 'invalid point'
        call os_ew_shift(p,mu2,b,v)
        write(*,*) b,v
      enddo
      end
""" + routine(q, beam, order))
    subprocess.run(['gfortran', '-O1', '-o', program, source], check=True)
    pars = physical.inputs()
    sector = 'ew' if order == 'QED' else 'qcd'
    rows, expected = [], []
    for E, c, mu in ((500, -.4, pars['MZ']), (800, .27, pars['MZ']),
                     (500, .79999, 500), (400, .13, 80)):
        if q == 'W+':
            import boson_pair
            fields = beam.replace('W+W-', 'WW')+'WW'
            points, options = boson_pair.frame(fields, E, c)
            momenta = [float(k) for x in points[:2] for k in x]
            momenta += [-float(k) for x in points[2:] for k in x]
            spins = [tuple(pol) for pol in options]
            angle = c

            def amplitude(fields, q, E, angle, spin, sector):
                return boson_pair.correction(fields, E, angle, spin)

        elif weak:
            v = weak_module().v
            fields, angle = beam, c
            infields, _, _, sign, points, *_ = v.kinematics(beam, q, E, c)
            momenta = [*points[:2], *(points[2:] if sign > 0 else points[2:][::-1])]
            momenta = [float(k) for p in momenta for k in p]
            spins = [v.STATES[f] for f in infields]+[(-1, 1)]*2
            amplitude = v.variation
        else:
            masses = {'A': 0., 'Z': pars['MZ'], 'h': pars['MH']}
            m = float(terms.external_data(q, 'ew', 'physical')[0])
            a, b = (masses[f]**2 for f in beam)
            e = (E*E+a-b)/(2*E)
            k = sqrt(e*e-a)
            p = sqrt(E**2/4-m*m)
            x = p*sqrt(1-c*c)
            momenta = [e, 0, 0, k, E-e, 0, 0, -k,
                       E/2, x, 0, p*c, E/2, -x, 0, -p*c]
            fields, angle = (beam, c) if beam in BEAMS else (beam[::-1], -c)
            spins = [SPINS[f] for f in fields]+[(-1, 1)]*2
            amplitude = terms.amplitude
        rows.append(' '.join(map(str, [mu**2, *momenta])))
        pieces = []
        for spin in product(*spins):
            born, t = amplitude(fields, q, E, angle, spin, sector)
            pole = t.uv+t.ir
            finite = t.finite+pole*log(mu**2/pars['MZ']**2)
            pieces.append((born*born, 2*born*finite, 2*born*pole))
        factor = (3 if q.lower() in QUARKS else 1)/(len(spins[0])*len(spins[1]))
        expected.append([float(terms.mp.re(sum(col))*factor) for col in zip(*pieces)])
    out = subprocess.check_output([program], text=True, input='\n'.join(rows)+'\n').splitlines()
    if len(out) != len(rows):
        raise ValueError('Incomplete OS comparison')
    largest = 0.
    for row, ref in zip(out, expected):
        if len(row.split()) != 3 or ref[0] <= 0:
            raise ValueError('Missing coefficient or vanishing Born')
        errors = [abs(x-y)/ref[0] for x, y in zip(map(float, row.split()), ref)]
        if not all(isfinite(e) and e < 1.e-10 for e in errors):
            raise ValueError(f'OS comparison failed for {beam} {q}: {row} vs {ref}')
        largest = max(largest, *errors)
    return largest


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--beams', choices=('neutral', 'charged', 'pair', 'all'), default='all')
    parser.add_argument('--order', choices=('QED', 'QCD', 'all'), default='all')
    args = parser.parse_args()
    if args.beams == 'pair' and args.order == 'QCD':
        parser.error('W-pair final states have no QCD correction at this order')
    with tempfile.TemporaryDirectory() as work:
        for order in ('QED', 'QCD') if args.order == 'all' else (args.order,):
            if args.beams in ('pair', 'all') and order == 'QED':
                values = [check(Path(work), beam, 'W+') for beam in BEAMS + ('W+W-',)]
                print(f'{4*len(values)} QED checks with outgoing Ws. Maximum difference '
                      f'{max(values):.3g} in Born units.', flush=True)
            if args.beams in ('charged', 'all'):
                values = [check(Path(work), beam, q, True, order)
                          for beam, q in weak_module().channels()
                          if order == 'QED' or q.lower() in QUARKS]
                print(f'{4*len(values)} {order} checks with W beams. Maximum difference '
                      f'{max(values):.3g} in Born units.', flush=True)
            if args.beams in ('neutral', 'all'):
                beams = BEAMS + tuple(b[::-1] for b in BEAMS if b[0] != b[1])
                fields = LEPTONS + QUARKS if order == 'QED' else QUARKS
                values = [check(Path(work), beam, q, False, order)
                          for beam, q in product(beams, fields)]
                print(f'{4*len(values)} {order} neutral beam checks. Maximum difference '
                      f'{max(values):.3g} in Born units.', flush=True)
