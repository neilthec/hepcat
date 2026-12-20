#!/usr/bin/env python3
"""MadLoop projections for the charged current in e- e+ > W- W+."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-weak-box-madloop'))
import boxes
import imaginary
sys.path.insert(0, str(HERE.parent/'ew-ww-madloop'))
import ww

# MadLoop supplies absolute internal PDGs but signed attached lines.
# The off-shell neutrino identifies the charged current. Keep both ends.
SECTORS = {'fermion': (11, 12, 23), 'charged': (11, 23, 24),
           'neutral': (12, 23, 24), 'scalar': (11, 24, 25), 'photon': (11, 22, 24),
           'self': ()}


def generate(name):
    if name == 'self':
        mask = ('(n==2)*(struct_pdgs.count(12)+struct_pdgs.count(-12)==2)'
                '*((loop_pdgs.count(11)*loop_pdgs.count(24))'
                '+(loop_pdgs.count(12)*loop_pdgs.count(23)))')
    else:
        mask = '(n==3)*(struct_pdgs.count(12)+struct_pdgs.count(-12)==1)'
        mask += ''.join(f'*(loop_pdgs.count({pdg})==1)' for pdg in SECTORS[name])
    ww.pair.generate(name, ['import model WeakBoxes-full',
        f'generate e- e+ > w- w+ [virt=QED] --loop_filter={mask}'])
    print(name, 'generated', flush=True)


def compile_probe(name):
    expected = '4 Born, 2 loops, 0 R2, 0 UV'
    if 'Contributing diagrams generated: '+expected not in Path(name+'.log').read_text():
        raise ValueError('Unexpected loop counts for '+name)
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if not re.search(r'DATA IDEN/\s*4/', source) or not re.search(r'NCOMB\s*=\s*36\b', source):
        raise ValueError('Unexpected W spin or color factors')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.o').unlink(missing_ok=True)
    shutil.copyfile(ww.HERE/'virtual.f', folder/'check_sa.f')
    with Path(name+'.build').open('w') as build:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True, stdout=build,
                           stderr=subprocess.STDOUT)
    imaginary.link_projection(name, folder)
    return folder


def link_shell_probe(name, folder, window):
    """Preserve external squared masses at the scalar integral interface."""
    raw = Path('MG/vendor/CutTools/src/cts/cts_loopfunctions.f90').read_text()
    start = raw.index('  subroutine get_mp_bloop')
    masses = {ww.closed.parameters(beam)[key]**2
              for beam in ('e', 'x') for key in ('Me', 'MW')}
    # t is spacelike. Keep zero and the positive shells disjoint.
    edges = [0., *sorted(masses)]
    if any(b-a <= 2*float(window) for a, b in zip(edges, edges[1:])):
        raise ValueError('Overlapping mass windows')

    def restore(match):
        x = match[1]
        replacements = [match[0]]
        for sq in sorted(masses):
            replacements.append(f'    if (abs({x}-{sq}_16)<{window}_16) {x}=real({sq}_8,16)')
        return '\n'.join(replacements)

    code, n = re.subn(r'call contr\(.*?,(k\d+)\)', restore, raw[start:])
    if n != 10:
        raise ValueError('Unexpected invariant evaluation in CutTools')
    Path('shell.f90').write_text(raw[:start]+code)
    inc = Path('MG/vendor/CutTools/includects').resolve()
    lines = Path(name+'.build').read_text().splitlines()
    link, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    subprocess.run([link[0], '-fPIC', '-O2', '-I'+str(inc), '-c', 'shell.f90'], check=True)
    link.insert(link.index('-lcts'), str(Path('shell.o').resolve()))
    link[link.index('-o')+1] = 'check_shell'
    subprocess.run(link, cwd=folder, check=True)
    link[link.index('CT_interface.o')] = 'CT_imag.o'
    link[link.index('-o')+1] = 'check_imag_shell'
    subprocess.run(link, cwd=folder, check=True)


def scan(name, folder, params, mode, project, shell=False):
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
    text = ww.physical.set_card(card.read_text(), dict(params, lamWS=0.))
    card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+', r'\g<1>0.0', text))
    points = ww.POINTS
    data = f'{len(points)} {len(points)}\n'+''.join(f'{e} {u}\n' for e, u in points)
    exe = './check'+('_imag' if project else '')+('_shell' if shell else '')
    run = subprocess.run([exe], cwd=folder, input=data,
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    run.check_returncode()
    return run.stdout


def projections(out, params):
    values = {}
    for line in out.splitlines():
        if not line.startswith(('WHELICITY', 'WAVERAGE')):
            continue
        kind, idx, *row = line.split()
        if not 1 <= int(idx) <= len(ww.POINTS):
            raise ValueError('Invalid point index')
        key = ww.POINTS[int(idx)-1]
        if kind == 'WAVERAGE':
            if not abs(float(row.pop(0))-params['MU_R']) <= 1.e-12:
                raise ValueError('Unexpected scale')
        else:
            a, b, c, d = map(int, row[:4])
            if abs(a) != 1 or abs(b) != 1 or abs(c) > 1 or abs(d) > 1:
                raise ValueError('Unexpected spin label')
            key = (*key, a, b, 2*c, 2*d)
            row = row[4:]
        if row.pop() != '120':
            raise ValueError('MadLoop status at '+str(key))
        if key in values or len(row) != 4 or not all(math.isfinite(float(x)) for x in row):
            raise ValueError('Invalid result at '+str(key))
        B, V, P, D = map(float, row)
        values[key] = [B, D, P, V]
    if len(values) != 37*len(ww.POINTS):
        raise ValueError('Missing data')
    for key in ww.POINTS:
        spins = [v for h, v in values.items() if h[:2] == key and len(h) == 6]
        if len(spins) != 36 or not values[key][0] > 0:
            raise ValueError('Invalid helicities or Born at '+str(key))
        for summed, average in zip(zip(*spins), values[key]):
            if abs(math.fsum(summed)/4-average) > 1.e-11*values[key][0]:
                raise ValueError('Spin sum at '+str(key))
    return values


def check(name, folder, beam, writers, variant=''):
    def sample(tag, mode=4, scale=1, project=False):
        params = ww.closed.parameters(beam)
        params['MU_R'] *= scale
        raw = Path(name+'-'+beam+tag+variant+'.raw')
        if folder is not None:
            raw.write_text(scan(name, folder, params, mode, project, bool(variant)))
        return projections(raw.read_text(), params)

    data = sample('')
    reverse = sample('-reverse', mode=5)
    imag = sample('-imag', project=True)
    reversed_imag = sample('-reverse-imag', mode=5, project=True)
    doubled = sample('-double', scale=2)
    doubled_imag = sample('-double-imag', scale=2, project=True)
    errors = []
    rows = {}
    for key, row in sorted(data.items()):
        norm = data[key[:2]][0]
        if any(direct[key][:3] != im[key][:3] for direct, im in
               [(data, imag), (reverse, reversed_imag), (doubled, doubled_imag)]):
            raise ValueError('Projection changed the tree or poles')
        expected = [*row[:3], row[3]+math.log(4)*row[2]]
        errors.append((abs(row[1])/norm,
                       max(abs(x-y) for x, y in zip(row, reverse[key]))/norm,
                       abs(imag[key][3]-reversed_imag[key][3])/norm,
                       max(abs(x-y) for x, y in zip(expected, doubled[key]))/norm,
                       abs(imag[key][3]-doubled_imag[key][3])/norm))
        rows[key] = [*row, imag[key][3]]
        if writers:
            writers[int(len(key) == 6)].writerow([name, beam, *key, *rows[key]])
    worst = list(map(max, zip(*errors)))
    print(name, beam, variant, 'double pole, reversal (real, imag), scale (real, imag) / Born', worst,
          flush=True)
    if max(worst) > 1.e-11:
        raise ValueError('Failed validation check')
    return rows


def photon_checks(folder, writers, native):
    # Store native values for comparison, then repeat with the external
    # squared masses kept at the scalar interface. Confirm that widening
    # the identification window by a factor of ten changes no result.
    data = {}
    for tag, window, output in [('', None, native), ('shell', '1.e-9', writers),
                                ('wide', '1.e-8', None)]:
        if window and folder:
            link_shell_probe('photon', folder, window)
        for beam in ('e', 'x'):
            data[tag, beam] = check('photon', folder, beam, output, tag)
    for beam in ('e', 'x'):
        reference = data['shell', beam]
        for variant in ('', 'wide'):
            errors = [max(abs(row[i]-data[variant, beam][k][i])/reference[k[:2]][0]
                          for k, row in reference.items()) for i in range(5)]
            print(beam, variant or 'native', 'vs shell / Born', errors)
            if max(errors[:3]) > 1.e-11 or (variant and max(errors) > 1.e-11):
                raise ValueError('Check scalar input treatment')


def tables(avg, hel):
    writers = [csv.writer(f, lineterminator='\n') for f in (avg, hel)]
    for i, writer in enumerate(writers):
        writer.writerow(('sector beam energy cosine '+('h1 h2 h3 h4 ' if i else '')+
                         'born double_pole single_pole finite imaginary').split())
    return writers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse', action='store_true', help='reuse the generated projects')
    mode.add_argument('--replay', action='store_true', help='read the saved raw MadLoop results')
    args = parser.parse_args()
    if not (args.reuse or args.replay):
        ww.pair.four.prepare(args.mg.resolve(), args.ufo.resolve())
        boxes.prepare()
        for name in SECTORS:
            generate(name)
    elif args.reuse:
        os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                          OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                          PYTHONDONTWRITEBYTECODE='1')
    with Path('averaged.csv').open('w') as averaged, Path('helicity.csv').open('w') as spin:
        writers = tables(averaged, spin)
        for name in SECTORS:
            folder = None if args.replay else compile_probe(name)
            if name == 'photon':
                with Path('native-photon-averaged.csv').open('w') as avg, \
                        Path('native-photon-helicity.csv').open('w') as hel:
                    photon_checks(folder, writers, tables(avg, hel))
            else:
                for beam in ('e', 'x'):
                    check(name, folder, beam, writers)


if __name__ == '__main__':
    main()
