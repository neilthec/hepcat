#!/usr/bin/env python3
"""Reproduce independent one-loop electroweak four-fermion benchmarks."""
import argparse
import csv
from math import isclose, isfinite, log, pi
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'sm-loop-madloop'))
from generate import prepare, card_value

CHANNELS = {
    'nm': 've ve~ > vm vm~',
    'm': 've ve~ > mu- mu+',
    'd': 've ve~ > d d~',
    'u': 've ve~ > u u~',
    'cross': 've vm > ve vm',
}
EXTRA = {'b': 've ve~ > b b~', 'ne': 've ve~ > ve ve~', 'e': 've ve~ > e- e+'}
CHARGED = {
    'm': 'e- e+ > mu- mu+', 'u': 'e- e+ > u u~', 'd': 'e- e+ > d d~',
    'b': 'e- e+ > b b~', 'e': 'e- e+ > e- e+', 'ne': 'e- e+ > ve ve~',
    'nm': 'e- e+ > vm vm~',
}
CURRENT = {'m': 've e+ > vm mu+', 'u': 've e+ > u d~'}
GROUPS = {'four': CHANNELS, 'extra': EXTRA, 'charged': CHARGED, 'current': CURRENT}
MZ, MW, MH, MT, AINV = 91.188, 80.419, 125., 173., 132.507


def export(name, processes):
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model/'restrict_with_b_mass_no_widths.dat').read_text()
    # Keep pole switches distinct during restriction. Set them to one at run time.
    for key, value in dict(MB=0., ymb=0., epsUV=1.123, epsIR=1.234,
                           MW=MW, MZ=MZ, MH=MH, MT=MT, ymt=MT,
                           aEWM1=AINV, MU_R=MZ).items():
        card = card_value(card, key, value)
    (model/'restrict_four.dat').write_text(card)
    commands = ['set automatic_html_opening False', 'set auto_update 0',
                'set nb_core 1', 'set output_dependencies external',
                'set ninja None', 'set collier None', 'set gauge Feynman',
                'import model loop_qcd_qed_sm-four']
    for i, particles in enumerate(processes.values()):
        cmd = 'add process' if i else 'generate'
        commands.append(f'{cmd} {particles} [virt=QED]')
    commands.extend((f'output standalone {name} -f', 'quit', ''))
    Path(name+'.mg5').write_text('\n'.join(commands))
    with Path(name+'.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', name+'.mg5'], stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    if not Path(name, 'Cards/param_card.dat').is_file():
        raise RuntimeError(f'Export failed, see {name}.log')


def check_export(name):
    orders = re.findall(r'Chosen coupling orders configuration: (.*)', Path(name+'.log').read_text())
    if len(orders) != len(GROUPS[name]) or any('QCD=0' not in line for line in orders):
        raise ValueError(f'Expected a pure electroweak correction, see {name}.log')
    counts = re.findall(r'(\d+) Born, (\S+) loops, (\d+) R2, (\d+) UV', Path(name+'.log').read_text())
    nu, f = ('1', '26(+7)', '17', '6'), ('1', '41(+12)', '27', '10')
    up = ('2', '77(+22)', '51', '16')
    mixed = ('2', '73(+15)', '36', '16')
    expected = {
        'four': [nu, f, f, f, nu],
        'current': [('1', '32(+3)', '9', '6'), ('1', '35(+3)', '9', '6')],
        'extra': [('1', '45(+12)', '27', '10'), ('2', '52(+14)', '34', '12'), mixed],
        'charged': [('2', '76(+22)', '51', '16'), up, up, ('2', '85(+22)', '51', '16'),
                    ('4', '152(+44)', '102', '32'), mixed, f],
    }
    if counts != expected[name]:
        raise ValueError(f'Unexpected electroweak content, see {name}.log')


def compile_probe(name, channel):
    processes = GROUPS[name]
    folders = []
    for folder in Path(name, 'SubProcesses').glob('P*_*'):
        source = (folder/'loop_matrix.f').read_text()
        if 'Process: '+processes[channel]+' [ virt = QED ]' in source:
            folders.append(folder)
    folder, = folders
    source = (folder/'loop_matrix.f').read_text()
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES', source)[1]
    if not re.search(r'DATA IDEN/\s*4/', source):
        raise ValueError('Expected MG spin average over four incoming combinations')
    n = int(re.search(r'NCOMB\s*=\s*(\d+)', source)[1])
    if n != 16:
        raise ValueError('Expected sixteen helicity combinations')
    driver = (HERE/'four.f').read_text().replace('@PREFIX@', prefix).replace('@NCOMB@', str(n))
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'-'+channel+'.build').open('w') as log:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    return folder


def sample(folder, channel, energy, angle, scale=MZ, mode=4, phi=0.):
    params = folder.parents[1]/'Cards/MadLoopParams.dat'
    text = params.read_text()
    for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                          UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                          CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools='.FALSE.').items():
        text, n = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
        if n != 1:
            raise ValueError('Expected one '+key)
    params.write_text(text)
    card = params.with_name('param_card.dat')
    text = card.read_text()
    for key, value in dict(MW=MW, MZ=MZ, MH=MH, MT=MT, ymt=MT, aEWM1=AINV,
                          MU_R=scale, epsUV=1, epsIR=1).items():
        text = card_value(text, key, value)
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    card.write_text(text)
    run = subprocess.run(['./check'], cwd=folder, input=f'{energy} {angle} {phi}\n', text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f'{folder.parents[1].name}-{channel}-{energy}-{angle}-{scale}-{mode}-{phi}.raw').write_text(run.stdout)
    run.check_returncode()
    line, = [x for x in run.stdout.splitlines() if x.startswith('VCHECK')]
    values = list(map(float, line.split()[1:]))
    if len(values) != 10 or not all(map(isfinite, values)) or values[-1] != (120 if mode == 4 else 110):
        raise ValueError('Invalid MadLoop result '+line)
    if values[:5] != [MZ, MW, MH, MT, scale]:
        raise ValueError('MadLoop mass or scale mismatch '+line)
    born, finite, single, double = values[5:9]
    inputs = [channel, MZ, MW, MH, MT, scale, 1/AINV, energy, angle]
    total = [*inputs, born, double, single, finite]
    pol = {}
    for raw in run.stdout.splitlines():
        if not raw.startswith('VHEL'):
            continue
        _, h1, h2, h3, h4, b, v, s, d, status = raw.split()
        hel = int(h1), int(h2), int(h3), int(h4)
        fixed = list(map(float, [b, d, s, v]))
        if any(abs(h) != 1 for h in hel) or hel in pol or int(status) != values[-1] or not all(map(isfinite, fixed)):
            raise ValueError('Invalid helicity probe '+raw)
        pol[hel] = fixed
    return [total] + [[*inputs, *h, *row] for h, row in sorted(pol.items())]

def close(x, y, label):
    if not isclose(x, y, rel_tol=1.e-8, abs_tol=5.e-13):
        raise ValueError(f'{label} mismatch: {x} vs {y}')


def validate(rows, group):
    charged = group == 'charged'
    name, mz, mw, _, _, mu, alpha, energy, angle, *native = rows[0]
    nc, t3, q = {
        'nm': (1, .5, 0), 'ne': (1, .5, 0), 'cross': (1, .5, 0),
        'm': (1, -.5, -1), 'e': (1, -.5, -1), 'u': (3, .5, 2/3),
        'd': (3, -.5, -1/3), 'b': (3, -.5, -1/3),
    }[name]
    s, t, u = energy**2, -energy**2*(1-angle)/2, -energy**2*(1+angle)/2
    cw2 = (mw/mz)**2
    sw2 = 1-cw2
    e2 = 4*pi*alpha
    g2 = e2/sw2
    gz2 = g2/cw2
    first = {-1: -.5+sw2, 1: sw2} if charged else {-1: .5}
    second = {-1: t3-sw2*q, 1: -sw2*q}
    qi = -1 if charged else 0
    tree = {}
    charges = (-qi, qi, q, -q)
    for h, a in first.items():
        for j, b in second.items():
            coefficient = gz2*a*b/(s-mz*mz) + e2*qi*q/s
            if q == qi and name in ('e', 'ne') and h == j:
                coefficient += gz2*a*b/(t-mz*mz) + e2*qi*q/t
            if q != qi and name in ('e', 'ne') and h == j == -1:
                coefficient += .5*g2/(t-mw*mw)
            tree[h, -h, j, -j] = nc*(s*(1+h*j*angle)*coefficient)**2
    if charged and name == 'e':
        for h in (-1, 1):
            tree[h, h, h, h] = (2*s*(e2/t + gz2*first[h]*first[-h]/(t-mz*mz)))**2
    if name == 'cross':
        tree = {(-1, -1, -1, -1): (2*s*gz2*.25/(t-mz*mz))**2}
    if group == 'current':
        tree = {(-1, 1, -1, 1): nc*(s*(1+angle)*.5*g2/(s-mw*mw))**2}
        q = 0 if name == 'm' else 2/3
        charges = (0, -1, q, 1-q)
    if len(rows) != 17:
        raise ValueError('Expected 16 helicities')
    # All-outgoing pair charges. For massless legs the two pairs
    # at each invariant have the same real logarithm.
    c1, c2, c3, c4 = charges
    charge2 = sum(c*c for c in charges)
    pairs = ((c1*c2+c3*c4, s), (c1*c3+c2*c4, -t), (c1*c4+c2*c3, -u))
    pole = -1.5*charge2 + 2*sum(c*log(mu*mu/v) for c, v in pairs)
    for row in rows[1:]:
        helicity = tuple(row[9:13])
        b, d, p, _ = row[-4:]
        close(b, tree.get(helicity, 0.), name+' Born '+str(helicity))
        norm = b*alpha/(2*pi)
        close(d, -norm*charge2, name+' double pole')
        close(p, norm*pole, name+' single pole')
    for i, x in enumerate(native):
        close(x, sum(r[-4+i] for r in rows[1:])/4, name+' average')


def scan(group):
    totals, helicities = [], []
    for name in GROUPS[group]:
        folder = compile_probe(group, name)
        central = sample(folder, name, 200., .3)
        print(central[0], flush=True)
        for rotated in (sample(folder, name, 200., .3, phi=.79),
                        sample(folder, name, 200., .3, mode=1)):
            validate(rotated, group)
            for a, b in zip(central, rotated):
                for x, y in zip(a[-4:], b[-4:]):
                    close(x, y, name+' azimuth or CutTools mode')
        shifted = sample(folder, name, 200., .3, scale=2*MZ)
        for a, b in zip(central, shifted):
            d, p, f = a[-3:]
            ell = log(4.)
            close(b[-1], f+ell*p+.5*ell**2*d, name+' scale shift')
        samples = [central, shifted] + [
            sample(folder, name, energy, angle)
            for energy in (130., 200., 300.) for angle in (-.64, .3, .79)
            if (energy, angle) != (200., .3)]
        for rows in samples:
            validate(rows, group)
            totals.append(rows[0])
            helicities.extend(rows[1:])
    prefix = '' if group == 'four' else group+'-'
    for file, data in [('virtual', totals), ('helicity', helicities)]:
        with Path(prefix+file+'.csv').open('w') as stream:
            out = csv.writer(stream, lineterminator='\n')
            header = 'channel mz mw mh mt mu alpha energy costheta'.split()
            if file == 'helicity':
                header += 'h1 h2 h3 h4'.split()
            out.writerow(header+'born double_pole single_pole finite'.split())
            out.writerows(data)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mg', type=Path)
    p.add_argument('ufo', type=Path)
    p.add_argument('--reuse', action='store_true')
    p.add_argument('--groups', nargs='+', choices=GROUPS.keys(), default=list(GROUPS))
    args = p.parse_args()
    if not args.reuse:
        prepare(args.mg.resolve(), args.ufo.resolve())
    for name in args.groups:
        if not args.reuse:
            export(name, GROUPS[name])
        check_export(name)
        scan(name)
