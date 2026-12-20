#!/usr/bin/env python3
"""Generate independent radiative vector decays in a private MG5 tree."""
import csv
import os
from math import isclose, isfinite, pi, sqrt
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent / 'sm-current-madloop'))
from compare import prepare

MZ, MW, ALPHA = 91.188, 80.419, 1/132.507
# loop_sm takes G_F as an input and derives the W mass.
GF = pi*ALPHA/(sqrt(2)*MW**2*(1-(MW/MZ)**2))


def export(mg):
    prepare(mg, with_loops=False)
    Path('tree.mg5').write_text('''set automatic_html_opening False
set auto_update 0
set nb_core 1
set output_dependencies external
import model loop_sm-no_widths
generate w+ > ve e+ a
add process w+ > u d~ a
add process z > e- e+ a
output standalone tree -f
quit
''')
    with Path('tree.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', 'tree.mg5'], stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    if not Path('tree/Cards/param_card.dat').is_file():
        raise RuntimeError('Export failed. Review tree.log.')
    if re.findall(r'Process has (\d+) diagrams', Path('tree.log').read_text()) != ['2', '3', '2']:
        raise ValueError('Unexpected radiative processes, see tree.log')


def match_inputs():
    card = Path('tree/Cards/param_card.dat')
    text = card.read_text()
    for key, value in [('aEWM1', 1/ALPHA), ('Gf', GF), ('MZ', MZ)]:
        pattern = r'(?m)^( +\d+ +)\S+( +# '+key+r' *)$'
        # The native LHA reader accepts at most 20 characters per value.
        number = format(value, '.16g').replace('e-0', 'e-')
        if len(number) > 20:
            raise ValueError('LHA value too wide for '+key)
        text, n = re.subn(pattern, lambda m: m[1]+number+m[2], text)
        if n != 1:
            raise ValueError('Expected one '+key)
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    card.write_text(text)


# Fractions of M^2. The last four test the 2:1 line and its two sides.
POINTS = [(.13, .27), (.27, .13), (.19, .51), (.45, .54),
          (.00001, .34), (.34, .00001), (.003, .001), (.0001, .0006),
          (.25, .125), (.40, .20), (.399, .20), (.401, .20)]


def sample(folder, channel, mass, index, x, y, rotate):
    s13, s23 = x*mass**2, y*mass**2
    run = subprocess.run(['./check'], cwd=folder, input=f'{s13} {s23} {rotate}\n',
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f'{channel}-{index}-{rotate}.raw').write_text(run.stdout)
    run.check_returncode()
    line, = [x for x in run.stdout.splitlines() if x.startswith('RADCHECK')]
    values = list(map(float, line.split()[1:]))
    if len(values) != 6 or not all(map(isfinite, values)) or values[-1] < 0:
        raise ValueError('Invalid matrix element '+line)
    for got, expect in zip(values[:5], [mass, MZ, MW, s13, s23]):
        if not isclose(got, expect, rel_tol=2e-14):
            raise ValueError('Unexpected MadGraph inputs '+line)
    return [channel, MZ, MW, ALPHA, s13, s23, values[-1]]


def run():
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    if len(sys.argv) == 2:
        export(Path(sys.argv[1]).resolve(strict=True))
    elif len(sys.argv) != 1 or not Path('tree/Cards/param_card.dat').is_file():
        raise ValueError('Provide the MG5 path in a fresh scratch directory')
    match_inputs()
    rows = []
    for channel, suffix, mass in [('ne', 'wp_veepa', MW), ('u', 'wp_udxa', MW),
                                  ('e', 'z_emepa', MZ)]:
        folder, = Path('tree/SubProcesses').glob('P*_'+suffix)
        if not re.search(r'DATA IDEN/\s*3/', (folder/'matrix.f').read_text()):
            raise ValueError('Expected average over three initial spins')
        (folder/'check_sa.f').write_text((HERE/'radiative.f').read_text())
        with Path(channel+'.build').open('w') as log:
            subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                           stdout=log, stderr=subprocess.STDOUT)
        for i, (x, y) in enumerate(POINTS):
            row, rotated = [sample(folder, channel, mass, i, x, y, j) for j in (0, 1)]
            if not isclose(row[-1], rotated[-1], rel_tol=5e-10, abs_tol=1e-24):
                raise ValueError(f'Rotation changed {row} to {rotated}')
            if channel == 'u' and x == 2*y:
                if row[-1] > 1e-24:
                    raise ValueError(f'Missing radiation zero at {row}')
            elif row[-1] <= 0:
                raise ValueError(f'Unexpected zero at {row}')
            rows.append(row)
    with Path('real.csv').open('w') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow('channel mz mw alpha s13 s23 born'.split())
        out.writerows(rows)


if __name__ == '__main__':
    run()
