#!/usr/bin/env python3
"""Embed a massive quark bubble in distinct-flavor scattering with MadLoop."""
import argparse
import csv
from math import isfinite, log, pi
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-charged-pair-madloop'))
import physical

CASES = {'annihilation': ('u u~ > d d~', 5),
         'scattering': ('u d > u d', 5),
         'top': ('u u~ > d d~', 6)}


def generate(mg, ufo):
    physical.pair.four.prepare(mg.resolve(), ufo.resolve())
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models/MassiveVacuum')
    dest.mkdir()
    for f in src.glob('*.py'):
        shutil.copyfile(f, dest/f.name)
    # The selected bubble includes the original massive R2 vertex.
    # Omit field and parameter shifts to compare bare coefficients.
    for key, end in [('particles', '# Wavefunction renormalization'),
                     ('CT_parameters', '# UV vertices'),
                     ('CT_vertices', '# UV vertices'),
                     ('CT_couplings', '# UV couplings')]:
        path = dest/(key+'.py')
        data = path.read_text()
        path.write_text(data[:data.index(end)])
    for name, (process, pdg) in CASES.items():
        mask = f'(n==2)*(loop_pdgs.count({pdg})==2)*(struct_pdgs.count(21)==2)'
        physical.pair.generate(name, ['import model MassiveVacuum-full',
            f'generate {process} QED=0 [virt=QCD] --loop_filter={mask}'])
        print('Generated', name, flush=True)


SAMPLES = [(e, c) for e in (2., 25., 300., 500.) for c in (-.64, .30)]
MASS = {'u': 'MU', 'd': 'MD', 's': 'MS', 'c': 'MC', 'b': 'MB', 't': 'MT'}


def parameters(slot, flavor, scale=1):
    values = physical.inputs()
    data = (HERE.parents[2]/'models/vars1.mdl').read_text()
    G, = [float(line.split('|')[1]) for line in data.splitlines()
          if line.split('|')[0].strip() == 'GG']
    values['aS'] = G**2/(4*pi)
    values['lamWS'] = 0.
    values['MU_R'] *= scale
    values[MASS[slot]] = values['ym'+slot] = values[MASS[flavor]]
    return values


def compile_probe(name):
    content = Path(name+'.log').read_text()
    if ('Contributing diagrams generated: 1 Born, 1 loops, 1 R2, 0 UV' not in content or
            'QED=0' not in content):
        raise ValueError('Check loop content and coupling orders in '+name)
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    calls = (folder/'helas_calls_ampb_1.f').read_text()
    process, pdg = CASES[name]
    rational = 'R2_GGT' if pdg == 6 else 'R2_GGB'
    if 'Process: '+process+' QED=0' not in source or 'R2_GGQ,'+rational not in calls:
        raise ValueError('Missing the selected Born process or mass-dependent R2')
    if not re.search(r'DATA IDEN/\s*36/', source) or not re.search(r'NCOMB\s*=\s*16\b', source):
        raise ValueError('Unexpected initial average or spin count')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.o').unlink(missing_ok=True)
    shell = 'MDL_MT' if CASES[name][1] == 6 else 'MDL_MB'
    probe = (HERE/'vacuum.f').read_text().replace('@MASS@', shell)
    probe = probe.replace('@TIMELIKE@', '.FALSE.' if name == 'scattering' else '.TRUE.')
    (folder/'check_sa.f').write_text(probe)
    with Path(name+'.build').open('w') as log:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True,
                           stdout=log, stderr=subprocess.STDOUT)
    phase_probe(name, folder)
    return folder


def phase_probe(name, folder):
    """Take the imaginary part of both CutTools and the local R2 sum."""
    edits = {
        'CT_interface': [(f'DBLE(RES({i}))', f'DIMAG(RES({i}))') for i in (1, 2, 3)],
        'loop_matrix': [('DBLE(CFTOT*AMPL(K,I)*CTEMP)', 'DIMAG(CFTOT*AMPL(K,I)*CTEMP)')],
        'mp_compute_loop_coefs': [
            ('REAL(CFTOT*AMPL(K,I)*CTEMP', 'REAL(-IMAG1*CFTOT*AMPL(K,I)*CTEMP'),
            ('REAL(DP_CFTOT*DP_AMPL(K,I)*DP_CTEMP', 'REAL(-DP_IMAG1*DP_CFTOT*DP_AMPL(K,I)*DP_CTEMP')]
    }
    log = Path(name+'.build').read_text().splitlines()
    cmd, = [shlex.split(line) for line in log if '-o check check_sa.o ' in line]
    for file, substitutions in edits.items():
        src = (folder/(file+'.f')).read_text()
        for old, new in substitutions:
            if src.count(old) != 1:
                raise ValueError('Changed projection '+old)
            src = src.replace(old, new)
        stem = file+'_phase'
        (folder/(stem+'.f')).write_text(src)
        subprocess.run([cmd[0], '-fPIC', '-ffixed-line-length-132', '-c', stem+'.f'],
                       cwd=folder, check=True)
        cmd[cmd.index(file+'.o')] = stem+'.o'
    cmd[cmd.index('check')] = 'check_phase'
    subprocess.run(cmd, cwd=folder, check=True)


def run(name, folder, values, mode, phase, raw):
    card = Path(name, 'Cards/MadLoopParams.dat')
    text = card.read_text()
    for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                           UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                           CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools='.TRUE.').items():
        text, count = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
        if count != 1:
            raise ValueError(key)
    card.write_text(text)
    card = Path(name, 'Cards/param_card.dat')
    text = re.sub(r'(?m)# aS \(Note:.*$', '# aS', card.read_text())
    text = physical.set_card(text, values)
    card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+', r'\g<1>0.0', text))
    data = f'{len(SAMPLES)}\n'+''.join(f'{e} {u}\n' for e, u in SAMPLES)
    exe = './check_phase' if phase else './check'
    with raw.open('w') as log:
        subprocess.run([exe], cwd=folder, input=data, text=True, stdout=log,
                       stderr=subprocess.STDOUT, check=True)


def scan(name, folder, slot, flavor, tag, phase=False, mode=4, scale=1):
    values = parameters(slot, flavor, scale)
    raw = Path(f'{name}-{flavor}-{tag}'+('-phase' if phase else '')+'.raw')
    if folder:
        run(name, folder, values, mode, phase, raw)
    lines = [l.split() for l in raw.read_text().splitlines() if l.startswith('VACUUM')]
    if len(lines) != len(SAMPLES):
        raise ValueError('Missing points in '+str(raw))
    u, d, m = (values[k] for k in ('MU', 'MD', MASS[slot]))
    masses = [u, d, u, d] if name == 'scattering' else [u, u, d, d]
    rows = []
    for i, ((e, c), line) in enumerate(zip(SAMPLES, lines), 1):
        marker, index, *record, status = line
        if status != '120' or int(index) != i or len(record) != 12:
            raise ValueError('Unexpected MadLoop status or data shape')
        if not all(map(isfinite, map(float, record))):
            raise ValueError('Nonfinite output')
        a, b, g, h, mass, q2, mu, alpha_s, B, V, P, D = map(float, record)
        if name == 'scattering':
            target = -(e*e-(u+d)**2)*(e*e-(u-d)**2)*(1-c)/(2*e*e)
        else:
            target = e*e
        for actual, expected in zip((a, b, g, h, mass, q2, mu, alpha_s),
                                    [*masses, m, target, values['MU_R'], values['aS']]):
            if abs(actual-expected) > 1.e-13*abs(expected):
                raise ValueError(f'Unexpected input {actual} vs {expected}')
        if B <= 0:
            raise ValueError('Nonpositive Born')
        rows.append((q2, B, D, P, V))
    return rows


def compare(name, folder, slot, flavor):
    variants = {}
    for phase in (False, True):
        variants['central', phase] = scan(name, folder, slot, flavor, 'central', phase)
        variants['reverse', phase] = scan(name, folder, slot, flavor, 'reverse', phase, mode=5)
        variants['scale', phase] = scan(name, folder, slot, flavor, 'scale', phase, scale=2)
    rows, errors = [], []
    mass = parameters(slot, flavor)[MASS[slot]]
    for i, (e, c) in enumerate(SAMPLES):
        q2, B, D, P, V = variants['central', False][i]
        _, _, imag_D, imag_P, imag_V = variants['central', True][i]
        errors.append(max(abs(D), abs(imag_D), abs(imag_P))/B)
        for phase in (False, True):
            point = variants['central', phase][i]
            if point[:2] != (q2, B):
                raise ValueError('Absorptive probe changed the kinematics or Born')
            for tag in ('reverse', 'scale'):
                expected = list(point)
                if tag == 'scale':
                    expected[4] += log(4)*point[3]
                errors.append(max(abs(x-y)/B for x, y in zip(variants[tag, phase][i], expected)))
        if q2 < 4*mass**2:
            errors.append(abs(imag_V)/B)
        rows.append((e, c, q2, B, D, P, V, imag_V, imag_P))
    print(name, slot, flavor, 'largest normalized control residual', max(errors), flush=True)
    if max(errors) > 1.e-10:
        raise ValueError('Failed analyticity, reversal or scale check')
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse', action='store_true', help='use the already exported projects')
    mode.add_argument('--replay', action='store_true', help='repeat checks from saved raw logs')
    args = parser.parse_args()
    if not (args.reuse or args.replay):
        generate(args.mg, args.ufo)
    values = {}
    with open('vacuum.csv', 'w') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(('channel slot flavor mass energy cosine q2 mu alpha_s born '
                         'double_pole single_pole finite imaginary imag_single_pole').split())
        for name, (_, pdg) in CASES.items():
            folder = None if args.replay else compile_probe(name)
            slot = 't' if pdg == 6 else 'b'
            for flavor in (['t'] if slot == 't' else MASS):
                params = parameters(slot, flavor)
                mass, mu, alpha = [params[k] for k in (MASS[slot], 'MU_R', 'aS')]
                for e, c, q2, *row in compare(name, folder, slot, flavor):
                    writer.writerow([name, slot, flavor, mass, e, c, q2, mu, alpha, *row])
                    B = row[0]
                    ratios = [x/B for x in row[1:]]
                    key = (flavor, q2)
                    if key in values and max(abs(x-y) for x, y in zip(ratios, values[key])) > 1.e-10:
                        raise ValueError('Angle or test-slot dependence')
                    values[key] = ratios


if __name__ == '__main__':
    main()
