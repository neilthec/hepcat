#!/usr/bin/env python3
"""Cross-check the compiled native EW variation with the standalone MadLoop grids."""
import csv
from math import isfinite, sqrt
from pathlib import Path
import subprocess
import tempfile

from inclusive import cases, ROOT
from inclusive_ct import routine, terms


def matrix(directory, name, beam, field):
    with (directory/(name+'.csv')).open() as f:
        for r in csv.DictReader(f):
            if (r['beam'], r['field']) == (beam, field):
                yield tuple(float(r[k]) for k in ('energy', 'cosine', 'mu')), r


def check(folder, beam, field, ref=None):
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
""" + routine(beam, field))
    subprocess.run(['gfortran', '-O1', '-o', program, source], check=True)
    neutrino = beam.startswith('n')
    if ref is None:
        ref = ROOT/'tests/checks'/('neutral-pair-madloop' if neutrino else 'charged-pair-full-madloop')
    expected = {}
    for key, row in matrix(ref, 'averaged', beam, field):
        if key in expected:
            raise ValueError('Duplicate reference')
        expected[key] = [float(row['born'])/(4 if neutrino else 1), 0., 0.]
    seen = set()
    for key, row in matrix(ref, 'subtractions', beam, field):
        spin = tuple(row['h'+str(i)] for i in range(1, 5))
        if (key, spin) in seen:
            raise ValueError('Duplicate spin')
        seen.add((key, spin))
        expected[key][1] += float(row['ct_re'])/4
        expected[key][2] += float(row['ct_pole'])/4
    if len(expected) != 4 or len(seen) != (16 if neutrino else 64):
        raise ValueError('Missing reference point')
    rows = []
    mi, mf = [float(terms.external_data(q, 'ew', 'physical')[0]) for q in (beam, field)]
    for energy, c, mu in expected:
        e = energy/2
        k, p = sqrt(e*e-mi*mi), sqrt(e*e-mf*mf)
        x = p*sqrt(1-c*c)
        values = [mu**2, e, 0, 0, k, e, 0, 0, -k, e, x, 0, p*c, e, -x, 0, -p*c]
        rows.append(' '.join(map(str, values)))
    out = subprocess.check_output([program], text=True, input='\n'.join(rows)+'\n').splitlines()
    if len(out) != len(rows):
        raise ValueError('Incomplete comparison')
    largest = 0.
    for result, ref in zip(out, expected.values()):
        if len(result.split()) != 3 or ref[0] <= 0:
            raise ValueError('Missing coefficient or vanishing Born')
        errors = [abs(x-y)/ref[0] for x, y in zip(map(float, result.split()), ref)]
        if not all(isfinite(e) and e < 1.e-10 for e in errors):
            raise ValueError(f'OS comparison failed for {beam} {field}: {result} vs {ref}')
        largest = max(largest, *errors)
    print(beam, field, largest, flush=True)
    return largest


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as work:
        error = max(check(Path(work), beam, field) for _, beam, field in cases())
        print(f'180 checks of Born and counterterms. Maximum difference {error:.3g} in Born units.')
