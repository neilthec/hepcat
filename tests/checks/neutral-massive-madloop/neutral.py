#!/usr/bin/env python3
"""MadLoop check of Z decays with model 1 charged masses retained."""
import argparse
import csv
from math import fsum, isfinite, log, pi
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-ww-full-madloop'))
import on_shell
import shifts_neutrino
sys.path.insert(0, str(HERE.parent/'gluon-quark-vacuum-madloop'))
import vacuum

physical = on_shell.ww.physical
FLAVORS = {'ne': ('ve', 'Me'), 'nm': ('vm', 'MM'), 'nl': ('vt', 'MTA')}


def prepare_model(mg, ufo):
    physical.pair.four.prepare(mg.resolve(), ufo.resolve())
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models/FullNeutral')
    dest.mkdir()
    for f in src.glob('*.py'):
        shutil.copyfile(f, dest/f.name)
    for key, end in [('particles', '# Wavefunction renormalization'),
                     ('CT_parameters', '# UV vertices'),
                     ('CT_vertices', '# UV vertices'),
                     ('CT_couplings', '# UV couplings')]:
        path = dest/(key+'.py')
        data = path.read_text()
        path.write_text(data[:data.index(end)])
    return dest


def generate(mg, ufo):
    prepare_model(mg, ufo)
    # Generate separate processes to keep the actual partner mass
    # in each open-line integral, including the scalar interactions.
    for name, (field, _) in FLAVORS.items():
        physical.pair.generate(name, ['import model FullNeutral-full',
            f'generate z > {field} {field}~ [virt=QED]'])
        print('Generated', name, flush=True)

def compile_probe(name, *, uv_terms=0, phase=True):
    if f'Contributing diagrams generated: 1 Born, 7 loops, 2 R2, {uv_terms} UV' not in Path(name+'.log').read_text():
        raise ValueError('Unexpected loop content for '+name)
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    field, key = FLAVORS[name]
    if (f'Process: z > {field} {field}~ [ virt = QED ]' not in source
            or not re.search(r'DATA IDEN/\s*3/', source)):
        raise ValueError('Unexpected process or spin average')
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES', source)[1]
    if 'MDL_'+key.upper() not in (folder/'coef_construction_1.f').read_text():
        raise ValueError('Missing massive charged partner')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE.parent/'neutral-madloop'/'neutral.f').read_text().replace('@PREFIX@', prefix)
    # Lower the integral tolerance below the square of the electron mass.
    anchor = '      IMPLICIT NONE'
    driver = driver.replace(anchor, '      USE avh_olo_forCutTools, ONLY: olo_onshell\n'+anchor)
    marker = '      CALL '+prefix+'SLOOPMATRIX_THRES(P,ANS,-1D0,ACC,STATUS)'
    if driver.count(marker) != 1:
        raise ValueError('Unexpected spin-summed probe')
    driver = driver.replace(marker, marker+'\n      CALL olo_onshell(1D-9)\n'+marker)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True, stdout=log,
                           stderr=subprocess.STDOUT)
    if phase:
        vacuum.phase_probe(name, folder)
    return folder


def scan(name, folder, scale, angle, mode, phase):
    params = physical.inputs()
    params['MU_R'] *= scale
    raw = Path(f'{name}-{scale}-{angle}-{mode}'+('-phase' if phase else '')+'.raw')
    if folder:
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
        text = physical.set_card(card.read_text(), dict(params, lamWS=0.))
        card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+', r'\g<1>0.0', text))
        exe = './check_phase' if phase else './check'
        with raw.open('w') as log:
            subprocess.run([exe], cwd=folder, input=f'{angle}\n', text=True,
                           stdout=log, stderr=subprocess.STDOUT, check=True)
    data = {}
    for line in raw.read_text().splitlines():
        if not line.startswith(('VCHECK', 'VHEL')):
            continue
        marker, *values, status = line.split()
        if status != '120' or not all(map(isfinite, map(float, values))):
            raise ValueError('Unreliable MadLoop result in '+str(raw))
        if marker == 'VCHECK':
            key = ()
            if list(map(float, values[:6])) != [params[k] for k in ('MZ','MZ','MW','MH','MT','MU_R')]:
                raise ValueError('Unexpected parent or loop masses')
        else:
            a, b, c = map(int, values[:3])
            key = (2*a, b, c)
        if key in data:
            raise ValueError('Repeated spin choice')
        B, V, P, D = map(float, values[-4:])
        data[key] = (B, D, P, V)
    expected = {(a, b, c) for a in (-2,0,2) for b in (-1,1) for c in (-1,1)}
    if set(data) != expected | {()} or not data[()][0] > 0:
        raise ValueError('Missing spin data')
    for values, avg in zip(zip(*(data[k] for k in expected)), data[()]):
        if abs(fsum(values)/3 - avg) > 1.e-11*data[()][0]:
            raise ValueError('Inconsistent fixed-spin sum')
    return data


def compare(name, folder, averaged, helicity):
    params = physical.inputs()
    mass = params[FLAVORS[name][1]]
    base = {}
    errors = []
    cw2 = (params['MW']/params['MZ'])**2
    tree = 4*pi*params['MZ']**2/(6*params['aEWM1']*cw2*(1-cw2))
    for scale in (1, 2):
        uv, finite = shifts_neutrino.counterterm(mass, scale)
        for angle in (.6, -.27):
            rows = {(mode, phase): scan(name, folder, scale, angle, mode, phase)
                    for mode in (4, 5) for phase in (False, True)}
            norm = rows[4, False][()][0]
            for spin in sorted(rows[4, False]):
                B, D, P, V = rows[4, False][spin]
                BI, DI, PI, VI = rows[4, True][spin]
                if B != BI:
                    raise ValueError('Projection changed Born square')
                ct_uv, ct_finite = 2*B*uv, 2*B*finite
                result = (B, D, P, V, ct_uv, ct_finite, P+ct_uv, V+ct_finite, VI, PI)
                expected = tree
                if spin:
                    h = spin[0]/2
                    expected *= .75*(1-h*angle)**2 if h else 1.5*(1-angle**2)
                if spin and spin[1:] != (-1, 1):
                    expected = 0.
                    errors.append(max(map(abs, result))/norm)
                errors.append(abs(B-expected)/norm)
                errors.append(max(abs(D), abs(DI), abs(PI), abs(P+ct_uv))/norm)
                for phase in (False, True):
                    errors.append(max(abs(x-y) for x, y in
                        zip(rows[4, phase][spin], rows[5, phase][spin]))/norm)
                key = (angle, spin)
                if scale == 1:
                    base[key] = result
                else:
                    old = base[key]
                    errors.append(abs(V-old[3]-log(4)*P)/norm)
                    errors.append(max(abs(result[i]-old[i]) for i in (0, 2, 7, 8))/norm)
                if not spin and angle != .6:
                    errors.append(max(abs(x-y) for x, y in zip(result, first))/norm)
                elif not spin:
                    first = result
                writer = helicity if spin else averaged
                writer.writerow([name, mass, params['MZ'], params['MU_R']*scale, angle, *spin, *result])
    print(name, 'largest normalized control difference', max(errors), flush=True)
    if max(errors) > 1.e-10:
        raise ValueError('Check poles, rotation, helicities, scale or reversal')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse', action='store_true', help='use already generated MadLoop projects')
    mode.add_argument('--replay', action='store_true', help='repeat checks from raw outputs')
    args = parser.parse_args()
    if not (args.reuse or args.replay):
        generate(args.mg, args.ufo)
    with open('averaged.csv', 'w') as avg, open('helicity.csv', 'w') as hel:
        writers = [csv.writer(f, lineterminator='\n') for f in (avg, hel)]
        for i, writer in enumerate(writers):
            writer.writerow(('channel mass mz mu cosine '+('h1 h2 h3 ' if i else '')+
                             'born double_pole bare_pole bare_finite ct_uv ct_finite single_pole '
                             'finite imaginary imag_single_pole').split())
        for name in FLAVORS:
            folder = None if args.replay else compile_probe(name)
            compare(name, folder, *writers)


if __name__ == '__main__':
    main()
