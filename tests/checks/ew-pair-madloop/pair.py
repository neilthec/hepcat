#!/usr/bin/env python3
"""MadLoop references with a massless initial pair and massive final pair."""
import argparse
import csv
from math import fsum, isclose, isfinite, log, pi, sqrt
import os
from pathlib import Path
import re
import subprocess
import sys

from numpy.polynomial.legendre import leggauss

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'ew-four-madloop'))
import four

# Reuse the massless-pair CutTools and helicity probes, substituting
# the on-shell momenta, the channels and the restriction card.
GROUPS = {'pair': {'nt': 've ve~ > t t~', 'et': 'e- e+ > t t~'},
          'bottom': {'nb': 've ve~ > b b~'}}
four.HERE = HERE
four.GROUPS = GROUPS
MB = 4.7
MZ, MW, MH, MT, AINV = four.MZ, four.MW, four.MH, four.MT, four.AINV
SAMPLE = (500., .3)


def generate(name, commands):
    prefix = ['set automatic_html_opening False', 'set auto_update 0',
              'set nb_core 1', 'set output_dependencies external',
              'set ninja None', 'set collier None', 'set gauge Feynman']
    script = prefix + commands + [f'output standalone {name} -f', 'quit', '']
    Path(name+'.mg5').write_text('\n'.join(script))
    with Path(name+'.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', name+'.mg5'], stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    if not Path(name, 'Cards/param_card.dat').is_file():
        raise RuntimeError(f'See {name}.log for the export error')


def export():
    four.export('pair', GROUPS['pair'])
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model/'restrict_four.dat').read_text()
    card = four.card_value(four.card_value(card, 'MB', MB), 'ymb', MB)
    (model/'restrict_bottom.dat').write_text(card)
    generate('bottom', ['import model loop_qcd_qed_sm-bottom',
                        'generate ve ve~ > b b~ [virt=QED]'])
    generate('real', ['import model loop_qcd_qed_sm-four',
                      'generate ve ve~ > t t~ a'])


def check_export(group):
    source = Path(group+'.log').read_text()
    orders = re.findall(r'Chosen coupling orders configuration: (.*)', source)
    counts = re.findall(r'(\d+) Born, (\S+) loops, (\d+) R2, (\d+) UV', source)
    expected = {'pair': [('1', '67(+12)', '27', '12'), ('2', '121(+22)', '51', '20')],
                'bottom': [('1', '71(+10)', '27', '12')]}
    if (len(orders) != len(GROUPS[group]) or any('QCD=0' not in x for x in orders)
            or counts != expected[group]):
        raise ValueError(f'Unexpected coupling orders or loop counts in {group}.log')


def close(x, y, label, scale=1.):
    if not isclose(x, y, rel_tol=1.e-8, abs_tol=5.e-13*scale):
        raise ValueError(f'{label} mismatch: {x} vs {y}')


def validate(rows):
    name, mz, mw, _, mt, mu, alpha, energy, angle, *average = rows[0]
    if len(rows) != 17:
        raise ValueError('Expected 16 helicities')
    mass, t3, q = (MB, -.5, -1/3) if name == 'nb' else (mt, .5, 2/3)
    charged = name == 'et'
    qi = -1 if charged else 0
    s = energy**2
    beta = sqrt(1-4*mass**2/s)
    sw2 = 1-(mw/mz)**2
    e2 = 4*pi*alpha
    initial = {-1: -.5+sw2, 1: sw2} if charged else {-1: .5}
    final = {-1: t3-sw2*q, 1: -sw2*q}
    tree = {}
    for h, left in initial.items():
        c = {j: e2*(qi*q+s*left*right/(sw2*(1-sw2)*(s-mz*mz)))
             for j, right in final.items()}
        for j in (-1, 1):
            chiral = .5*((1+beta)*c[j]+(1-beta)*c[-j])
            tree[h, -h, j, -j] = 3*((1+h*j*angle)*chiral)**2
            tree[h, -h, j, j] = 3*(1-angle**2)*(mass/energy*(c[j]+c[-j]))**2
    # Universal infrared poles. The mixed term is odd under exchange
    # of the final momenta and vanishes for neutrino beams.
    rapidity = log(s*(1+beta)**2/(4*mass*mass))
    pole = 2*q*q*((1+beta*beta)*rapidity/(2*beta)-1)
    pole -= qi*qi*(3+2*log(mu*mu/s))
    pole -= 4*qi*q*log((1+beta*angle)/(1-beta*angle))
    for row in rows[1:]:
        h = tuple(row[9:13])
        b, d, p, _ = row[-4:]
        close(b, tree.get(h, 0.), name+' Born '+str(h))
        norm = b*alpha/(2*pi)
        close(d, -norm*2*qi*qi, name+' double pole')
        close(p, norm*pole, name+' single pole')
    for i, x in enumerate(average):
        close(x, fsum(r[-4+i] for r in rows[1:])/4, name+' helicity sum')


def compile_virtual(group, name):
    # Some versions of make round the driver timestamp to whole seconds.
    # A rate probe and a spin probe in that second use different programs.
    for folder in Path(group, 'SubProcesses').glob('P*_*'):
        if 'Process: '+GROUPS[group][name]+' [ virt = QED ]' in (folder/'loop_matrix.f').read_text():
            (folder/'check_sa.o').unlink(missing_ok=True)
    if name == 'nb':
        card = Path(group, 'Cards/param_card.dat')
        text = four.card_value(four.card_value(card.read_text(), 'MB', MB), 'ymb', MB)
        card.write_text(text)
    return four.compile_probe(group, name)


def scan():
    sums, spins = [], []
    for group, channels in GROUPS.items():
        check_export(group)
        for name in channels:
            folder = compile_virtual(group, name)
            central = four.sample(folder, name, *SAMPLE)
            print(central[0], flush=True)
            validate(central)
            for other in (four.sample(folder, name, *SAMPLE, phi=.79),
                          four.sample(folder, name, *SAMPLE, mode=1)):
                validate(other)
                for a, b in zip(central, other):
                    for x, y in zip(a[-4:], b[-4:]):
                        close(x, y, name+' azimuth or CutTools mode')
            shifted = four.sample(folder, name, *SAMPLE, scale=2*MZ)
            for a, b in zip(central, shifted):
                d, p, f = a[-3:]
                ell = log(4.)
                close(b[-1], f+ell*p+.5*ell**2*d, name+' scale shift')
            samples = [central, shifted] + [
                four.sample(folder, name, energy, angle)
                for energy in (400., 500., 750.) for angle in (-.64, .3, .79)
                if (energy, angle) != SAMPLE]
            for rows in samples:
                validate(rows)
                for row in rows:
                    row.insert(5, MB if name == 'nb' else 0.)
                sums.append(rows[0])
                spins.extend(rows[1:])
    for file, data in [('virtual', sums), ('helicity', spins)]:
        with Path(file+'.csv').open('w') as stream:
            out = csv.writer(stream, lineterminator='\n')
            header = 'channel mz mw mh mt mb mu alpha energy costheta'.split()
            if file == 'helicity':
                header += 'h1 h2 h3 h4'.split()
            out.writerow(header+'born double_pole single_pole finite'.split())
            out.writerows(data)



def compile_rates(group, name):
    # First ensure the same cards and reduction as in the fixed-angle check.
    folder = compile_virtual(group, name)
    validate(four.sample(folder, name, *SAMPLE))
    source = (folder/'loop_matrix.f').read_text()
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES', source)[1]
    driver = (HERE/'rates.f').read_text()
    mass = 'MDL_MB' if name == 'nb' else 'MDL_MT'
    driver = driver.replace('@PREFIX@', prefix).replace('@MASS@', mass)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'-rates.build').open('w') as log:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    return folder


def integral(folder, name, order, energy=500.):
    nodes, weights = leggauss(order)
    data = [f'{order} {energy}'] + [str(c) for c in nodes]
    run = subprocess.run(['./check'], cwd=folder, input='\n'.join(data)+'\n', text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f'{name}-{order}.raw').write_text(run.stdout)
    run.check_returncode()
    rows = [line for line in run.stdout.splitlines() if line.startswith('ANGLE')]
    if len(rows) != order:
        raise ValueError(name+' incomplete angle sweep')
    mass = MB if name == 'nb' else MT
    beta = sqrt(1-4*mass**2/energy**2)
    terms = []
    for line, z, w in zip(rows, nodes, weights):
        c, mu, b, f, p, d, status = map(float, line.split()[1:])
        if c != z or mu != MZ or status != 120 or not all(map(isfinite, (b, f, p, d))):
            raise ValueError(name+' malformed result '+line)
        # Undo the initial average of four. Include the two-body phase
        # space for an equal-mass pair and the flux, integrating d cos.
        factor = 4*beta*w/(32*pi*energy**2)
        terms.append([factor*v for v in (b, d, p, f)])
    values = [fsum(column) for column in zip(*terms)]
    return [name, energy, MZ, order, *values]


def rates():
    with Path('rates.csv').open('w') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow('channel energy mu order born double_pole single_pole finite'.split())
        for group, name in [('pair', 'nt'), ('bottom', 'nb')]:
            folder = compile_rates(group, name)
            rows = [integral(folder, name, order) for order in (16, 32, 64 if name == "nt" else 256)]
            for row in rows:
                print(row, flush=True)
                out.writerow(row)
            for row in rows[:-1]:
                for i in range(4, 7):
                    close(row[i], rows[-1][i], name+' angular integral', rows[-1][4])


def radiation():
    folder, = Path('real/SubProcesses').glob('P*_vevex_ttxa')
    source = (folder/'matrix.f').read_text()
    if not re.search(r'DATA IDEN/\s*4/', source):
        raise ValueError('Unexpected real spin average')
    card = Path('real/Cards/param_card.dat')
    text = card.read_text()
    for key, value in dict(MW=MW, MZ=MZ, MH=MH, MT=MT, ymt=MT, aEWM1=AINV).items():
        text = four.card_value(text, key, value)
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    card.write_text(text)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text((HERE/'real.f').read_text())
    with Path('real.build').open('w') as log:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    with Path('real.csv').open('w') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow('channel energy r c x y px nx py ny pz nz average'.split())
        for energy in (400., 500., 750.):
            for r in (.0001, .19, .45, .89):
                for c in (-.95, .35, .985):
                    run = subprocess.run(['./check'], cwd=folder, input=f'{energy} {r} {c}\n',
                                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                    Path(f'real-{energy}-{r}-{c}.raw').write_text(run.stdout)
                    run.check_returncode()
                    line, = [k for k in run.stdout.splitlines() if k.startswith('RPHOTON')]
                    x, y, *averages = map(float, line.split()[1:])
                    if len(averages) != 6 or not all(v > 0 and isfinite(v) for v in averages):
                        raise ValueError('Invalid photon result '+line)
                    delta = r*(energy**2-4*MT**2)
                    beta = sqrt(1-4*MT**2/(energy**2-delta))
                    close(x, .5*delta*(1-beta*c), 'top photon invariant')
                    close(y, .5*delta*(1+beta*c), 'antitop photon invariant')
                    physical = [4*v for v in averages]
                    out.writerow(['nt', energy, r, c, x, y, *physical, fsum(physical)/6])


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
        four.prepare(args.mg.resolve(), args.ufo.resolve())
        export()
    scan()
    rates()
    radiation()
