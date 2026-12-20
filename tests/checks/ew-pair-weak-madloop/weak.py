#!/usr/bin/env python3
"""Weak remainder checks with unrenormalized MadLoop."""
import argparse
import csv
from math import log
import os
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-weak-box-madloop'))
import boxes
import imaginary


def rational():
    # Use native EW rational vertices. No UV, field or parameter counterterms.
    import shutil
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models/WeakRational')
    shutil.copytree('MG/models/WeakBoxes', dest, ignore=shutil.ignore_patterns('*.pkl','__pycache__'))
    vertices = (src/'CT_vertices.py').read_text()
    couplings = (src/'CT_couplings.py').read_text()
    keys = ['V_R2'+p for p in ('AA','AZ','ZZ','HH','G0G0')]
    for f in ('ee','mm','tt','bb'):
        keys += ['V_'+('R2' if p in ('A','Z') else '')+f+p+('2' if f in ('tt','bb') else '')
                 for p in ('A','Z','H','G0')]
    keep = [vertices[:vertices.index('################')]]
    for key in keys:
        i = vertices.index(key+' = CTVertex(')
        keep.append(vertices[i:vertices.index("type = 'R2')", i)+len("type = 'R2')")])
    vertices = '\n'.join(keep)
    (dest/'CT_vertices.py').write_text(vertices+'\n')
    keep = [couplings[:couplings.index('################')]]
    for c in sorted(set(re.findall(r'\bC\.(\w+)', vertices))):
        block = re.search(r'(?ms)^'+c+r'\s*=\s*Coupling\(.*?\}\)', couplings)
        if not block:
            raise ValueError('Missing '+c)
        keep.append(block[0])
    (dest/'CT_couplings.py').write_text('\n'.join(keep)+'\n')


def generate(name, sector, field):
    particles, _, _ = boxes.FINAL[field]
    # Remove loops with a photon or gluon. All one- and two-line loops
    # must also be free of closed fermions. MG uses unsigned PDGs here.
    fcount = '+'.join(f'loop_pdgs.count({i})' for i in [1,2,3,4,5,6,11,12,13,14,15,16])
    mask = f'(loop_pdgs.count(22)==0)*(loop_pdgs.count(21)==0)*((n>=3)+({fcount}==0))'
    model = 'WeakBoxes' if sector=='weak' else 'WeakRational'
    boxes.physical.pair.generate(name, ['import model '+model+'-full',
        f'generate e- e+ > {particles} [virt=QED] --loop_filter={mask}'])
    print(name, 'generated', flush=True)


def compile_probe(name, sector, field):
    loops = 218 if field == 'm' else 276
    count = 0 if sector == 'weak' else {'t': 31, 'b': 30, 'm': 22}[field]
    expected = f'4 Born, {loops}(+1) loops, {count} R2, 0 UV'
    if sector == 'closed':
        expected = '4 Born, 145(+194) loops, 57 R2, 0 UV'
    if 'Contributing diagrams generated: '+expected not in Path(name+'.log').read_text():
        raise ValueError('Unexpected loop counts for '+name)
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if not re.search(r'DATA IDEN/\s*4/', source) or not re.search(r'NCOMB\s*=\s*16\b', source):
        raise ValueError('Unexpected spin or color normalization')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.o').unlink(missing_ok=True)
    driver = (boxes.HERE/'virtual.f').read_text().replace('@MASS@', boxes.FINAL[field][1])
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as build:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True, stdout=build,
                           stderr=subprocess.STDOUT)
    if sector == 'weak':
        imaginary.link_projection(name, folder)
    return folder


def sample(folder, params, mode, probe='check'):
    rows, spins = boxes.scan(folder, params, mode, probe)
    data = {(e, u): row for e, u, _, *row in rows}
    if len(data) != len(boxes.POINTS):
        raise ValueError('Duplicate averaged points')
    for h, row in spins.items():
        data[(500., .3, *h)] = row
    return data


def rows_for_field(name, sector, field, data):
    folder = compile_probe(name, sector, field)
    project = sector == 'weak'
    for beam in ('e', 'x') if field != 'm' else ('e',):
        params = boxes.physical.inputs()
        if beam == 'x':
            params['Me'] = params['yme'] = 35.
        mu = params['MU_R']
        raw = sample(folder, params, 4)
        imag = sample(folder, params, 4, 'check_imag') if project else None
        rev = sample(folder, params, 5)
        rev_imag = sample(folder, params, 5, 'check_imag') if project else None
        doubled = dict(params, MU_R=2*mu)
        scale = sample(folder, doubled, 4)
        scale_imag = sample(folder, doubled, 4, 'check_imag') if project else None
        errors = []
        for key, parts in sorted(raw.items()):
            e, u, *h = key
            born = raw[e, u][0]
            if project and imag[key][:-1] != parts[:-1]:
                raise ValueError('Projection changed tree or pole')
            # Columns are the tree square, double pole, single pole and finite
            # part. No IR divergence occurs in this weak block.
            expected = [*parts[:-1], parts[-1] + log(4)*parts[2]]
            errors.append((abs(parts[1])/born,
                           max(abs(x-y) for x, y in zip(parts, rev[key]))/born,
                           abs(imag[key][-1]-rev_imag[key][-1])/born if project else 0.,
                           max(abs(x-y) for x, y in zip(expected, scale[key]))/born,
                           abs(imag[key][-1]-scale_imag[key][-1])/born if project else 0.))
            point = (beam+field, e, u, mu, *h)
            if project:
                data[point] = [*parts, imag[key][-1]]
            else:
                if data[point][:3] != parts[:3]:
                    raise ValueError('Local rational terms changed a tree or pole')
                data[point].append(parts[-1])
        worst = list(map(max, zip(*errors)))
        print(name, beam, 'double pole, reversals (Re, Im), scale (Re, Im) / Born',
              worst, flush=True)
        if max(worst) > 1.e-11:
            raise ValueError('Unstable result')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    parser.add_argument('--reuse', action='store_true')
    args = parser.parse_args()
    if not args.reuse:
        boxes.physical.pair.four.prepare(args.mg.resolve(), args.ufo.resolve())
        boxes.prepare()
        rational()
    else:
        os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                          OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                          PYTHONDONTWRITEBYTECODE='1')
    data = {}
    for sector in ('weak', 'rational'):
        for field in boxes.FINAL:
            name = sector+field
            if not args.reuse:
                generate(name, sector, field)
            rows_for_field(name, sector, field, data)
    save(data)


def save(data):
    with Path('raw-averaged.csv').open('w') as out, Path('raw-helicity.csv').open('w') as spin:
        averaged = csv.writer(out, lineterminator='\n')
        helicities = csv.writer(spin, lineterminator='\n')
        kinematics = 'channel energy costheta mu'.split()
        amplitudes = 'born double_pole single_pole cuttools imaginary with_r2'.split()
        averaged.writerow([*kinematics, *amplitudes])
        helicities.writerow([*kinematics, 'h1', 'h2', 'h3', 'h4', *amplitudes])
        for point, row in data.items():
            if len(row) != 6:
                raise ValueError('Incomplete MadLoop response at '+str(point))
            writer = averaged if len(point) == 4 else helicities
            writer.writerow([*point, *row])


if __name__ == '__main__':
    main()
