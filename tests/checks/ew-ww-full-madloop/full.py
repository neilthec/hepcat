#!/usr/bin/env python3
"""Independent W-pair virtual interference using all electroweak loops."""
import argparse
import csv
import math
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-ww-current-madloop'))
import current
import on_shell

ww = current.ww


def generate(mg, ufo):
    ww.pair.four.prepare(mg.resolve(), ufo.resolve())
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models/AllEW')
    dest.mkdir()
    for f in src.glob('*.py'):
        shutil.copyfile(f, dest/f.name)
    # Retain every tree interaction and every local rational vertex.
    # The distributed UV parameters assume massless light fermions.
    for key, end in [('particles', '# Wavefunction renormalization'),
                     ('CT_parameters', '# UV vertices'),
                     ('CT_vertices', '# UV vertices'),
                     ('CT_couplings', '# UV couplings')]:
        path = dest/(key+'.py')
        data = path.read_text()
        path.write_text(data[:data.index(end)])
    ww.pair.generate('ww', ['import model AllEW-full',
                            'generate e- e+ > w- w+ [virt=QED]'])

def compile_probe():
    expected = '4 Born, 551(+3) loops, 102 R2, 0 UV'
    if 'Contributing diagrams generated: '+expected not in Path('ww.log').read_text():
        raise ValueError('Unexpected loop content')
    folder, = Path('ww/SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if not re.search(r'DATA IDEN/\s*4/', source) or not re.search(r'NCOMB\s*=\s*36\b', source):
        raise ValueError('Unexpected initial average or spin count')
    born = (folder/'born_matrix.f').read_text()
    if ('GC_68,GC_77,MDL_MZ' not in born or
            'AMP(1)+AMP(2)+AMP(3)+AMP(4)' not in born or
            not all(c+',AMP('+str(i)+')' in born
                    for i, c in enumerate(('GC_4', 'GC_71', 'GC_90', 'GC_58'), 1))):
        raise ValueError('Unexpected Born order or couplings')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.o').unlink(missing_ok=True)
    shutil.copyfile(ww.HERE/'virtual.f', folder/'check_sa.f')
    with Path('ww.build').open('w') as build:
        for cwd, target in ((Path('ww/Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True, stdout=build,
                           stderr=subprocess.STDOUT)
    return folder


def link_shell(folder, window):
    """Replay scalar integrals on the known external mass shells."""
    source = Path('MG/vendor/CutTools/src/cts/cts_loopfunctions.f90').read_text()
    start = source.index('  subroutine get_mp_bloop')
    masses = sorted({ww.closed.parameters(b)[k]**2 for b in ('e', 'x') for k in ('Me', 'MW')})
    if any(b-a <= 2*window for a, b in zip([0.]+masses, masses)):
        raise ValueError('Overlapping shell windows')

    def restore(match):
        q = match[1]
        return '\n'.join([match[0]]+[
            f'    if (abs({q}-{m}_16)<{window}_16) {q}=real({m}_8,16)' for m in masses])

    code, count = re.subn(r'call contr\(.*?,(k\d+)\)', restore, source[start:])
    if count != 10:
        raise ValueError('Unexpected invariant evaluation')
    Path('shell.f90').write_text(source[:start]+code)
    inc = Path('MG/vendor/CutTools/includects').resolve()
    lines = Path('ww.build').read_text().splitlines()
    command, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    subprocess.run([command[0], '-fPIC', '-O2', '-I'+str(inc), '-c', 'shell.f90'], check=True)
    command.insert(command.index('-lcts'), str(Path('shell.o').resolve()))
    command[command.index('check')] = 'check_shell'
    subprocess.run(command, cwd=folder, check=True)


def link_projections(folder):
    """Project the complex interference, leaving the original check intact."""
    ww.link_projection(folder)
    # The closed-fermion probe projects just the finite part of CutTools.
    # Include both poles for the complete virtual calculation.
    path = folder/'CT_interface_absorptive.f'
    text = path.read_text()
    for i in (2, 3):
        key = f'DBLE(RES({i}))'
        if text.count(key) != 1:
            raise ValueError('Unexpected pole projection')
        text = text.replace(key, key.replace('DBLE', 'DIMAG'))
    path.write_text(text)
    lines = Path('ww.build').read_text().splitlines()
    command, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    subprocess.run([command[0], '-fPIC', '-ffixed-line-length-132', '-c', path.name],
                   cwd=folder, check=True)
    for unit in ('CT_interface', 'loop_matrix', 'mp_compute_loop_coefs'):
        command[command.index(unit+'.o')] = unit+'_absorptive.o'
    for shell in (False, True):
        cmd = command.copy()
        if shell:
            cmd.insert(cmd.index('-lcts'), str(Path('shell.o').resolve()))
        cmd[cmd.index('check')] = 'check_phase'+('_shell' if shell else '')
        subprocess.run(cmd, cwd=folder, check=True)


def scan(folder, beam, variant, mode=4, samples=None, scale=1):
    params = ww.closed.parameters(beam)
    params['MU_R'] *= scale
    if folder:
        card = Path('ww/Cards/MadLoopParams.dat')
        text = card.read_text()
        for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                               UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                               CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools='.TRUE.').items():
            text, count = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
            if count != 1:
                raise ValueError(key)
        card.write_text(text)
        card = Path('ww/Cards/param_card.dat')
        text = ww.physical.set_card(card.read_text(), dict(params, lamWS=0.))
        card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+', r'\g<1>0.0', text))
        points = ww.POINTS if samples is None else samples
        count = len(points) if samples is None else 0
        data = f'{len(points)} {count}\n'+''.join(f'{e} {u}\n' for e, u in points)
        command = './check'+('_phase' if 'phase' in variant else '')
        if not variant.startswith('native'):
            command += '_shell'
        raw = Path(f'ww-{variant}-{beam}.raw')
        with raw.open('w') as log:
            subprocess.run([command], cwd=folder, input=data, text=True, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
        print('Generated', raw, flush=True)


def evaluate(beam, variant):
    text = Path(f'ww-{variant}-{beam}.raw').read_text()
    rows = current.projections(text, ww.closed.parameters(beam))
    other = Path(f'ww-{variant}-phase-{beam}.raw').read_text()
    phases = current.projections(other, ww.closed.parameters(beam))
    trees = {}
    for line in text.splitlines():
        if line.startswith('WTREE'):
            tag, i, a, b, c, d, *values = line.split()
            key = (*ww.POINTS[int(i)-1], int(a), int(b), 2*int(c), 2*int(d))
            if key in trees or len(values) != 5 or not all(map(math.isfinite, map(float, values))):
                raise ValueError('Wrong Born interference terms')
            trees[key] = list(map(float, values))
    if set(trees) != {k for k in rows if len(k) == 6}:
        raise ValueError('Missing spin projections')
    for point in ww.POINTS:
        terms = [v for k, v in trees.items() if k[:2] == point]
        trees[point] = [math.fsum(x)/4 for x in zip(*terms)]
    factors = on_shell.coefficients(beam)
    out = {}
    errors = []
    for key in sorted(rows):
        energy, cosine = key[:2]
        norm = rows[key[:2]][0]
        born, double, single, finite = rows[key]
        if phases[key][0] != born:
            raise ValueError('Absorptive projection changed the Born term')
        _, imag_double, imag_single, imag_finite = phases[key]
        tree = trees[key]
        ct = [2*math.fsum(c*w for c, w in zip(coeffs, tree)) for coeffs in zip(*factors[energy])]
        pole = single + ct[0] + ct[1]
        expected = on_shell.soft(beam, energy, cosine)*born
        errors.append([abs(x)/norm for x in (born-math.fsum(tree[:4]), complex(double, imag_double),
                                               complex(pole, imag_single)-expected)])
        out[key] = [*rows[key], *ct, pole, expected.real, finite+ct[2],
                    imag_double, imag_single, expected.imag, imag_finite]
    worst = list(map(max, zip(*errors)))
    print(beam, variant, 'Born split, double pole, soft residual / Born', worst, flush=True)
    if max(worst) > 1.e-10:
        raise ValueError('Failed Born split, double pole or soft test')
    return out


def tables(variant, prefix):
    with open(prefix+'averaged.csv', 'w') as avg, open(prefix+'helicity.csv', 'w') as hel:
        writers = [csv.writer(f, lineterminator='\n') for f in (avg, hel)]
        for i, writer in enumerate(writers):
            writer.writerow(('beam energy cosine '+('h1 h2 h3 h4 ' if i else '')+
                             'born double_pole bare_pole bare_finite ct_uv ct_ir ct_finite '
                             'single_pole soft_pole finite imag_double_pole imag_single_pole '
                             'imag_soft_pole imaginary').split())
        data = {}
        for beam in ('e', 'x'):
            for key, row in evaluate(beam, variant).items():
                data[(beam, *key)] = row
                writers[int(len(key) == 6)].writerow([beam, *key, *row])
    return data


def controls(folder, central):
    """Check a difficult angle at both beam masses with the full Born sum."""
    point = (750., -.64)
    for test in ('reverse', 'scale', 'wide'):
        if folder and test == 'wide':
            link_shell(folder, 1.e-8)
            link_projections(folder)
        for beam in ('e', 'x'):
            row = central[(beam, *point)]
            for phase in (False, True):
                variant = test+('-phase' if phase else '')
                scale = 2 if test == 'scale' else 1
                mode = 5 if test == 'reverse' else 4
                if folder:
                    scan(folder, beam, variant, mode, [point], scale)
                lines = Path(f'ww-{variant}-{beam}.raw').read_text().splitlines()
                record, = [s.split() for s in lines if s.startswith('WAVERAGE')]
                marker, idx, mu, B, V, P, D, status = record
                if status != '120' or abs(float(mu)-scale*ww.closed.parameters(beam)['MU_R']) > 1.e-12:
                    raise ValueError('Wrong control status or scale')
                target = [row[0], row[13], row[11], row[10]] if phase else [row[0], row[3], row[2], row[1]]
                target[1] += math.log(scale**2)*target[2]
                differences = [abs(float(x)-y)/row[0] for x, y in zip((B, V, P, D), target)]
                if not all(d < 1.e-11 for d in differences):
                    raise ValueError('Failed '+variant+' control '+str(differences))
                print(variant, beam, 'worst coefficient / Born', max(differences), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse', action='store_true', help='reuse the exported MadLoop project')
    mode.add_argument('--replay', action='store_true', help='repeat all checks using the raw logs')
    args = parser.parse_args()
    folder = None
    if not args.replay:
        if not args.reuse:
            generate(args.mg, args.ufo)
        folder = compile_probe()
        link_shell(folder, 1.e-9)
        link_projections(folder)
        for variant in ('shell', 'native', 'shell-phase', 'native-phase'):
            for beam in ('e', 'x'):
                scan(folder, beam, variant)
    central = tables('shell', '')
    native = tables('native', 'native-')
    for beam in ('e', 'x'):
        shifts = []
        for key, row in central.items():
            if key[0] == beam:
                shifts.append([abs(x-y)/central[key[:3]][0] for x, y in zip(row, native[key])])
        print(beam, 'maximum native vs shell differences / Born', list(map(max, zip(*shifts))))
    controls(folder, central)


if __name__ == '__main__':
    main()
