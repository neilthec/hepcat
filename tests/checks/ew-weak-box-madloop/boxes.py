#!/usr/bin/env python3
"""Independent MadLoop weak four-link checks at massive kinematics."""
import argparse
import csv
from math import fsum, isfinite
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-charged-pair-madloop'))
import physical

POINTS = [(e, u) for e in (400., 500., 750.) for u in (-.79, -.64, -.3, 0., .3, .64, .79)]
FINAL = {'t': ('t t~', 'MT', 5), 'b': ('b b~', 'MB', 6), 'm': ('mu- mu+', 'MM', 14)}
SECTORS = ('neutral', 'charged')


def prepare():
    # The selected four-fermion boxes have no UV or local R2 terms.
    # Omit the unrelated external leg and vertex counterterms.
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models/WeakBoxes')
    dest.mkdir()
    for f in src.glob('*.py'):
        shutil.copyfile(f, dest/f.name)
    for key, end in [('particles', '# Wavefunction renormalization'),
                     ('CT_parameters', '# UV vertices'),
                     ('CT_vertices', '################'),
                     ('CT_couplings', '################')]:
        path = dest/(key+'.py')
        data = path.read_text()
        path.write_text(data[:data.index(end)])


def export(name, sector, field):
    particles, _, partner = FINAL[field]
    mask = '(n==4)*(loop_pdgs.count(22)==0)'
    mask += '*(loop_pdgs.count(11)==1)' if sector == 'neutral' else (
        '*(loop_pdgs.count(12)==1)*(loop_pdgs.count('+str(partner)+')==1)')
    physical.pair.generate(name, ['import model WeakBoxes-full',
        f'generate e- e+ > {particles} [virt=QED] --loop_filter={mask}'])
    print(name, 'generated', flush=True)


def compile_probe(name, sector, field):
    expected = '4 Born, '+('18' if sector == 'neutral' else '4')+' loops, 0 R2, 0 UV'
    if 'Contributing diagrams generated: '+expected not in Path(name+'.log').read_text():
        raise ValueError('Unexpected weak loop counts for '+name)
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if not re.search(r'DATA IDEN/\s*4/', source):
        raise ValueError('Unexpected incoming spin average')
    if not re.search(r'NCOMB\s*=\s*16\b', source):
        raise ValueError('Expected 16 helicities')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.o').unlink(missing_ok=True)
    driver = (HERE/'virtual.f').read_text().replace('@MASS@', FINAL[field][1])
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as build:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True, stdout=build,
                           stderr=subprocess.STDOUT)
    return folder


def scan(folder, params, mode, probe='check', sample=(500., .3)):
    name = folder.parents[1].name
    card = Path(name, 'Cards/MadLoopParams.dat')
    text = card.read_text()
    for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                           UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                           CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools='.TRUE.').items():
        text, n = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
        if n != 1:
            raise ValueError(key)
    card.write_text(text)
    card = Path(name, 'Cards/param_card.dat')
    text = physical.set_card(card.read_text(), dict(params, lamWS=0.))
    card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+', r'\g<1>0.0', text))
    data = f'{sample[0]} {sample[1]}\n' + ''.join(f'{e} {u}\n' for e, u in POINTS)
    run = subprocess.run(['./'+probe], cwd=folder, input=data, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f"{name}-{params['Me']}-{params['MU_R']}-{mode}-{probe}-{sample[0]}.raw").write_text(run.stdout)
    run.check_returncode()
    rows = [list(map(float, line.split()[1:])) for line in run.stdout.splitlines() if line.startswith('WEAKBOX')]
    if len(rows) != len(POINTS):
        raise ValueError('Missing virtual results')
    results = []
    for (e, u), (mu, b, finite, single, double, status) in zip(POINTS, rows):
        if (status != 120 or mu != params['MU_R'] or b <= 0 or
                not all(map(isfinite, (b, double, single, finite)))):
            raise ValueError(f'At {e} and {u} status {status}, born {b}, scale {mu}')
        results.append([e, u, mu, b, double, single, finite])
    # A persistent fixed-helicity selection can break later native sums.
    # The spin-averaged s-channel Born rate must be quadratic in cos(theta).
    for energy in sorted(set(pt[0] for pt in POINTS)):
        samples = {u: b for e, u, _, b, *_ in results if e == energy}
        a = samples[0.]
        b = (samples[.79]-samples[-.79])/(2*.79)
        c = (samples[.79]+samples[-.79]-2*a)/(2*.79**2)
        if any(abs(y-(a+b*u+c*u*u)) > 5.e-13*y for u, y in samples.items()):
            raise ValueError('Unexpected angular dependence of the unpolarized Born term')
    # MadLoop's fixed-spin entry point suppresses the beam average.
    hel = {}
    for line in run.stdout.splitlines():
        if not line.startswith('WHELICITY'):
            continue
        _, h1, h2, h3, h4, born, finite, single, double, status = line.split()
        h = tuple(map(int, [h1, h2, h3, h4]))
        parts = list(map(float, [born, double, single, finite]))
        if (int(status) != 120 or h in hel or any(abs(i) != 1 for i in h) or
                not all(map(isfinite, parts)) or parts[0] < 0):
            raise ValueError('Invalid helicity result '+line)
        hel[h] = parts
    check, = [row for row in results if tuple(row[:2]) == sample]
    if len(hel) != 16:
        raise ValueError('Incomplete helicity scan')
    for i, x in enumerate(check[3:]):
        if abs(fsum(y[i] for y in hel.values())/4-x) > 5.e-13*check[3]:
            raise ValueError('The helicity sum differs from the native spin sum')
    return results, hel


def rows_for_field(name, sector, field, helicities):
    folder = compile_probe(name, sector, field)
    for beam in ('e', 'x') if field != 'm' else ('e',):
        p = physical.inputs()
        if beam == 'x':
            p['Me'] = p['yme'] = 35.
        rows, hel = scan(folder, p, 4)
        reversed_rows, rev_hel = scan(folder, p, 5)
        shifted, scale_hel = scan(folder, dict(p, MU_R=2*p['MU_R']), 4)
        errors = []
        born = fsum(parts[0] for parts in hel.values())/4
        for h, parts in sorted(hel.items()):
            helicities.writerow([sector, beam+field, 500., .3, p['MU_R'], *h, *parts])
            errors.append((max(abs(v)/born for v in parts[1:3]),
                           max(abs(x-y)/born for x,y in zip(parts, rev_hel[h])),
                           max(abs(x-y)/born for x,y in zip(parts, scale_hel[h]))))
        for row, rev, new in zip(rows, reversed_rows, shifted):
            b = row[3]
            errors.append((max(abs(v)/b for v in row[4:6]),
                           max(abs(x-y)/b for x,y in zip(row[3:],rev[3:])),
                           max(abs(x-y)/b for x,y in zip(row[3:],new[3:]))))
        worst = list(map(max, zip(*errors)))
        print(name, beam, 'poles, reversed, scale / Born', worst, flush=True)
        if max(worst) > 1.e-11:
            raise ValueError('Unstable or divergent result')
        for row in rows:
            yield [beam+field, *row]


def run(reuse):
    with Path('helicity.csv').open('w') as spin:
        helicities = csv.writer(spin, lineterminator='\n')
        helicities.writerow('sector channel energy costheta mu h1 h2 h3 h4 '
                            'born double_pole single_pole finite'.split())
        for sector in SECTORS:
            with Path(sector+'.csv').open('w') as out:
                writer = csv.writer(out, lineterminator='\n')
                writer.writerow('channel energy costheta mu born double_pole single_pole finite'.split())
                for field in FINAL:
                    name = sector+field
                    if not reuse:
                        export(name, sector, field)
                    writer.writerows(rows_for_field(name, sector, field, helicities))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    parser.add_argument('--reuse', action='store_true')
    args = parser.parse_args()
    if not args.reuse:
        physical.pair.four.prepare(args.mg.resolve(), args.ufo.resolve())
        prepare()
    else:
        os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                          OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                          PYTHONDONTWRITEBYTECODE='1')
    run(args.reuse)
