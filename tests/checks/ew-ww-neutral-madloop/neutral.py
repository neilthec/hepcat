#!/usr/bin/env python3
"""Independent MadLoop projections of the incoming neutral vertex for W pairs."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-ww-current-madloop'))
import current

ww = current.ww
# The external pair of W bosons joins a neutral line at the triangle.
# MadLoop lists absolute internal PDGs, but signed attached PDGs.
SECTORS = {
    'photon': (3, ['(loop_pdgs.count(11)==2)*(loop_pdgs.count(22)==1)']),
    'fermion': (7, ['(loop_pdgs.count(11)==2)*(loop_pdgs.count(23)+loop_pdgs.count(25)==1)',
                    '(loop_pdgs.count(12)==2)*(loop_pdgs.count(24)==1)']),
    'boson': (7, ['(loop_pdgs.count(11)==1)*(loop_pdgs.count(23)+loop_pdgs.count(25)==2)',
                  '(loop_pdgs.count(12)==1)*(loop_pdgs.count(24)==2)']),
}


def generate(name):
    mask = ('(n==3)*(struct_pdgs.count(22)+struct_pdgs.count(23)+struct_pdgs.count(25)==1)'
            '*('+'+'.join(SECTORS[name][1])+')')
    ww.pair.generate(name, ['import model WeakBoxes-full',
        f'generate e- e+ > w- w+ [virt=QED] --loop_filter={mask}'])
    print(name, 'generated', flush=True)


def setup(mg, ufo):
    ww.pair.four.prepare(mg.resolve(), ufo.resolve())
    current.boxes.prepare()
    for sector in SECTORS:
        generate(sector)


def compile_probe(name):
    expected = f'4 Born, {SECTORS[name][0]} loops, 0 R2, 0 UV'
    if 'Contributing diagrams generated: '+expected not in Path(name+'.log').read_text():
        raise ValueError('Unexpected loop content for '+name)
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if not re.search(r'DATA IDEN/\s*4/', source) or not re.search(r'NCOMB\s*=\s*36\b', source):
        raise ValueError('Unexpected W spin or color factors')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text((ww.HERE/'virtual.f').read_text())
    with Path(name+'.build').open('w') as build:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True, stdout=build,
                           stderr=subprocess.STDOUT)

    # A timelike photon vertex has an infrared pole with a phase.
    # Change only the final projection of the CutTools Laurent coefficients.
    text = (folder/'CT_interface.f').read_text()
    for i in (1, 2, 3):
        real = f'NORMALIZATION*2.0D0*DBLE(RES({i}))'
        if text.count(real) != 1:
            raise ValueError('Unexpected MadLoop projection')
        text = text.replace(real, real.replace('DBLE', 'DIMAG'))
    (folder/'CT_imag.f').write_text(text)
    lines = Path(name+'.build').read_text().splitlines()
    link, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    subprocess.run([link[0], '-fPIC', '-ffixed-line-length-132',
                    '-c', 'CT_imag.f', '-o', 'CT_imag.o'], cwd=folder, check=True)
    link[link.index('-o')+1] = 'check_imag'
    link[link.index('CT_interface.o')] = 'CT_imag.o'
    subprocess.run(link, cwd=folder, check=True)
    return folder


def reuse():
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1')


def check(name, folder, beam, writers, variant=''):
    def sample(tag, mode=4, scale=1, project=False):
        params = ww.closed.parameters(beam)
        params['MU_R'] *= scale
        raw = Path(name+'-'+beam+tag+variant+'.raw')
        if folder is not None:
            raw.write_text(current.scan(name, folder, params, mode, project, bool(variant)))
        return current.projections(raw.read_text(), params)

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
        if any(row[0] != data_set[key][0] for data_set in
               (imag, reverse, reversed_imag, doubled, doubled_imag)):
            raise ValueError('Projection changed the tree')
        error = []
        for direct, rev, scale in ((row, reverse[key], doubled[key]),
                                   (imag[key], reversed_imag[key], doubled_imag[key])):
            expected = [*direct[:3], direct[3]+math.log(4)*direct[2]]
            error.extend([abs(direct[1])/norm,
                          max(abs(x-y) for x, y in zip(direct, rev))/norm,
                          max(abs(x-y) for x, y in zip(expected, scale))/norm])
        errors.append(error)
        rows[key] = [*row, imag[key][3], imag[key][2]]
        if writers:
            writers[int(len(key) == 6)].writerow([name, beam, *key, *rows[key]])
    worst = list(map(max, zip(*errors)))
    print(name, beam, variant, 'double pole, reversal, scale (real then imaginary) / Born', worst,
          flush=True)
    if max(worst) > 1.e-11:
        raise ValueError('Failed validation check')
    return rows


def photon_checks(folder, writers, native):
    # Reuse the external shell replay in the W pair charged-current probe.
    # Here, s replaces the spacelike channel and lies outside all windows.
    for e, _ in ww.POINTS:
        if e <= 2*ww.closed.parameters('e')['MW']:
            raise ValueError('Invalid center-of-mass energy')
    data = {}
    for tag, window, output in [('', None, native), ('shell', '1.e-9', writers),
                                ('wide', '1.e-8', None)]:
        if window and folder:
            current.link_shell_probe('photon', folder, window)
        for beam in ('e', 'x'):
            data[tag, beam] = check('photon', folder, beam, output, tag)
    for beam in ('e', 'x'):
        reference = data['shell', beam]
        for variant in ('', 'wide'):
            errors = [max(abs(row[i]-data[variant, beam][k][i])/reference[k[:2]][0]
                          for k, row in reference.items()) for i in range(6)]
            print(beam, variant or 'native', 'vs shell / Born', errors)
            if max(*errors[:3], errors[5]) > 1.e-11 or (variant and max(errors) > 1.e-11):
                raise ValueError('Check scalar input treatment')


def tables(avg, hel):
    writers = [csv.writer(f, lineterminator='\n') for f in (avg, hel)]
    for i, writer in enumerate(writers):
        writer.writerow(('sector beam energy cosine '+('h1 h2 h3 h4 ' if i else '')+
                         'born double_pole single_pole finite imaginary imag_single_pole').split())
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
        setup(args.mg, args.ufo)
    elif args.reuse:
        reuse()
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
