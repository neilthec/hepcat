#!/usr/bin/env python3
"""Export MadLoop electroweak Z and W decay interferences at on-shell kinematics."""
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

Z_CHANNELS = {'ne': 've ve~', 'nm': 'vm vm~', 'nl': 'vt vt~',
            'e': 'e- e+', 'u': 'u u~', 'd': 'd d~', 'b': 'b b~'}
W_CHANNELS = {'ne': 've e+', 'u': 'u d~'}
MZ, MW, MH, MT, AINV = 91.188, 80.419, 125., 173., 132.507
SCANS = [(MW, MH, MT, MZ), (79., MH, MT, MZ), (MW, 140., MT, MZ),
         (MW, MH, 165., MZ), (MW, MH, MT, MZ*2)]


def export(charged):
    name = 'charged' if charged else 'neutral'
    parent = 'w+' if charged else 'z'
    channels = W_CHANNELS if charged else Z_CHANNELS
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model/'restrict_with_b_mass_no_widths.dat').read_text()
    # Keep epsUV and epsIR independent during restriction. Restore both
    # to one in each parameter card before calling the matrix element.
    for key, value in dict(MB=0., ymb=0., epsUV=1.123, epsIR=1.234,
                           MW=MW, MZ=MZ, MH=MH, MT=MT, ymt=MT,
                           aEWM1=AINV, MU_R=MZ).items():
        card = card_value(card, key, value)
    (model/'restrict_neutral.dat').write_text(card)
    commands = ['set automatic_html_opening False', 'set auto_update 0',
                'set nb_core 1', 'set output_dependencies external',
                'set ninja None', 'set collier None', 'set gauge Feynman',
                'import model loop_qcd_qed_sm-neutral']
    for i, particles in enumerate(channels.values()):
        cmd = 'add process' if i else 'generate'
        commands.append(f'{cmd} {parent} > {particles} [virt=QED]')
    commands.extend((f'output standalone {name} -f', 'quit', ''))
    Path(name+'.mg5').write_text('\n'.join(commands))
    with Path(name+'.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', name+'.mg5'], stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    if not Path(name, 'Cards/param_card.dat').is_file():
        raise RuntimeError(f'Export failed, see {name}.log')
    counts = re.findall(r'1 Born, (\d+) loops, (\d+) R2, 2 UV', Path(name+'.log').read_text())
    loops = [4, 6] if charged else [3, 3, 3, 4, 4, 4, 8]
    if counts != [(str(n), '1' if charged else '2') for n in loops]:
        raise ValueError(f'Unexpected electroweak content, see {name}.log')


def compile_probe(channel, name, charged):
    pattern = 'charged/SubProcesses/P*_wp_' if charged else 'neutral/SubProcesses/P*_z_'
    folder, = Path().glob(pattern + name)
    source = (folder/'loop_matrix.f').read_text()
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES', source)[1]
    if not re.search(r'DATA IDEN/\s*3/', source):
        raise ValueError('Expected spin average of three')
    if channel == 'ne' and not charged:
        for key in ('ne', 'nm', 'nl'):
            if 'Process: z > ' + Z_CHANNELS[key] + ' [ virt = QED ]' not in source:
                raise ValueError('Expected three degenerate neutrino flavors')
    driver = (HERE/'neutral.f').read_text().replace('@PREFIX@', prefix)
    (folder/'check_sa.f').write_text(driver)
    with Path(channel+'.build').open('w') as log:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    return folder


def sample(folder, channel, charged, mw, mh, mt, scale, angle, mode):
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
    for key, value in dict(MW=mw, MZ=MZ, MH=mh, MT=mt, ymt=mt, aEWM1=AINV,
                          MU_R=scale, epsUV=1, epsIR=1).items():
        text = card_value(text, key, value)
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    card.write_text(text)
    run = subprocess.run(['./check'], cwd=folder, input=f'{angle}\n', text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f'{channel}-{mw}-{mh}-{mt}-{scale}-{angle}-{mode}.raw').write_text(run.stdout)
    run.check_returncode()
    line, = [x for x in run.stdout.splitlines() if x.startswith('VCHECK')]
    values = list(map(float, line.split()[1:]))
    if len(values) != 11 or not all(map(isfinite, values)) or values[-1] != (120 if mode == 4 else 110):
        raise ValueError('Invalid MadLoop result '+line)
    if values[:6] != [mw if charged else MZ, MZ, mw, mh, mt, scale]:
        raise ValueError('MadLoop mass or scale mismatch '+line)
    born, finite, single, double = values[6:10]
    inputs = [MZ, mw, mh, mt, scale, 1/AINV]
    total = [channel, *inputs, born, double, single, finite]
    pol = {-1: [0.]*4, 1: [0.]*4}
    seen = set()
    for raw in run.stdout.splitlines():
        if not raw.startswith('VHEL'):
            continue
        _, z, f, fb, b, v, s, d, status = raw.split()
        hel = int(z), int(f), int(fb)
        if hel in seen or int(status) != values[-1]:
            raise ValueError('Invalid helicity probe '+raw)
        seen.add(hel)
        fixed = list(map(float, [b, d, s, v]))
        if hel[1] == hel[2]:
            check_close(fixed, [0.]*4, channel+' equal helicities')
        else:
            # SLOOPMATRIXHEL returns the result without the initial spin average.
            for i, x in enumerate(fixed):
                pol[hel[1]][i] += x/3
    if seen != {(z, f, g) for z in (-1, 0, 1) for f in (-1, 1) for g in (-1, 1)}:
        raise ValueError('Incomplete helicity scan')
    check_close([left+right for left, right in zip(pol[-1], pol[1])], total[-4:], channel+' spin sum')
    return [total, [channel+'L', *inputs, *pol[-1]], [channel+'R', *inputs, *pol[1]]]


def check_close(values, reference, label):
    for x, y in zip(values, reference):
        if not isclose(x, y, rel_tol=2e-10, abs_tol=2e-10):
            raise ValueError(f'{label} mismatch {x} vs {y}')


def check_normalization(row, charged):
    channel, mz, mw, _, _, mu, alpha, born, double, single, _ = row
    chirality = channel[-1] if channel[-1] in ('L', 'R') else None
    if chirality:
        channel = channel[:-1]
    nc, t3, q = {'ne': (1, .5, 0), 'e': (1, -.5, -1), 'u': (3, .5, 2/3),
                 'd': (3, -.5, -1/3), 'b': (3, -.5, -1/3)}[channel]
    cw2 = (mw/mz)**2
    sw2 = 1 - cw2
    if charged:
        tree = nc*mw**2/3 * 4*pi*alpha/sw2 if chirality != 'R' else 0.
        charge2, parent2, mass = q**2 + (1-q)**2, 1, mw
    else:
        left = (t3-q*sw2)**2 if chirality != 'R' else 0.
        right = (q*sw2)**2 if chirality != 'L' else 0.
        tree = 2*nc*mz**2/3 * 4*pi*alpha/(sw2*cw2) * (left + right)
        charge2, parent2, mass = 2*q*q, 0, mz
    a = tree*alpha/(2*pi)
    pole = -a*((1.5 + log((mu/mass)**2))*charge2 + parent2)
    check_close([born, double, single], [tree, -a*charge2, pole], channel+' tree or pole')


def scan(charged):
    totals, chiral = [], []
    cases = [('ne', 'veep'), ('u', 'udx')] if charged else [
        ('ne', 'vevex'), ('e', 'emep'), ('u', 'uux'), ('d', 'ddx'), ('b', 'bbx')]
    for channel, name in cases:
        folder = compile_probe(channel, name, charged)
        for i, point in enumerate(SCANS):
            rows = sample(folder, channel, charged, *point, .6, 4)
            if i == 0:
                central = rows
            for row in rows:
                check_normalization(row, charged)
            for cosine, mode in [(-.27, 4), (.6, 1)]:
                other = sample(folder, channel, charged, *point, cosine, mode)
                for probe, ref in zip(other, rows):
                    check_close(probe[-4:], ref[-4:], ref[0]+' rotation or reduction')
            totals.append(rows[0])
            chiral.extend(rows[1:])
        # Check the scale scan against the Laurent coefficients at mu=MZ.
        for base, shifted in zip(central, rows):
            double, single, finite = base[-3:]
            ell = log((shifted[5]/MZ)**2)
            check_close([shifted[-1]], [finite + ell*single + .5*ell**2*double],
                        base[0]+' scale dependence')
    for name, data in [('virtual', totals), ('chiral', chiral)]:
        with Path(name+'.csv').open('w') as f:
            out = csv.writer(f, lineterminator='\n')
            out.writerow('channel mz mw mh mt mu alpha born double_pole single_pole finite'.split())
            out.writerows(data)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mg', type=Path)
    p.add_argument('ufo', type=Path)
    p.add_argument('--charged', action='store_true', help='Generate W+ decays instead of Z decays')
    p.add_argument('--reuse', action='store_true')
    args = p.parse_args()
    if not args.reuse:
        prepare(args.mg.resolve(), args.ufo.resolve())
        export(args.charged)
    scan(args.charged)
