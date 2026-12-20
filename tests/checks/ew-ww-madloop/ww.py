#!/usr/bin/env python3
"""Independent MadLoop closed-fermion contribution to W pair production."""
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
sys.path.insert(0, str(HERE.parent/'ew-fermion-pair-madloop'))
import closed

pair, physical, ct = closed.pair, closed.physical, closed.ct
POINTS = [(e, u) for e in (400., 500., 750.) for u in (-.64, .30, .79)]


def export():
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models/WFermions')
    dest.mkdir()
    for f in src.glob('*.py'):
        shutil.copyfile(f, dest/f.name)
    for name, marker in [('particles', '# Wavefunction renormalization'), ('CT_parameters', '# UV vertices')]:
        f = dest/(name+'.py')
        data = f.read_text()
        f.write_text(data[:data.index(marker)])
    source = (src/'CT_couplings.py').read_text()
    compiled = (src/'CT_vertices.py').read_text()
    keep = [compiled[:compiled.index('################')]]
    for key in ['AA', 'AZ', 'ZZ', 'HH', 'AWW', 'ZWW', 'WWH']:
        i = compiled.index('V_R2'+key+' = CTVertex(')
        keep.append(compiled[i:compiled.index("type = 'R2')", i)+len("type = 'R2')")])
    vertices = '\n'.join(keep)
    (dest/'CT_vertices.py').write_text(vertices+'\n')
    keep = [source[:source.index('################')]]
    for c in sorted(set(re.findall(r'\bC\.(\w+)', vertices))):
        block = re.search(r'(?ms)^'+c+r'\s*=\s*Coupling\(.*?\}\)', source)
        if not block:
            raise ValueError('Missing '+c)
        keep.append(block[0])
    (dest/'CT_couplings.py').write_text('\n'.join(keep)+'\n')
    fcount = '+'.join(f'loop_pdgs.count({i})' for i in [1, 2, 3, 4, 5, 6, 11, 12, 13, 14, 15, 16])
    mask = '(n>=2)*('+fcount+'==n)'
    pair.generate('ww', ['import model WFermions-full',
                         'generate e- e+ > w- w+ [virt=QED] --loop_filter='+mask])


def link_projection(folder):
    # Project Im(B*V) both after reduction and in the local rational sum.
    # Keep the ordinary executable for the real part and pole checks.
    substitutions = {
        'CT_interface':[('DBLE(RES(1))', 'DIMAG(RES(1))')],
        'loop_matrix':[('DBLE(CFTOT*AMPL(K,I)*CTEMP)', 'DIMAG(CFTOT*AMPL(K,I)*CTEMP)')],
        'mp_compute_loop_coefs':[
            ('REAL(CFTOT*AMPL(K,I)*CTEMP', 'REAL(-IMAG1*CFTOT*AMPL(K,I)*CTEMP'),
            ('REAL(DP_CFTOT*DP_AMPL(K,I)*DP_CTEMP', 'REAL(-DP_IMAG1*DP_CFTOT*DP_AMPL(K,I)*DP_CTEMP')]
    }
    lines = Path('ww.build').read_text().splitlines()
    command,  = [shlex.split(x) for x in lines if '-o check check_sa.o ' in x]
    for unit, changes in substitutions.items():
        src = (folder/(unit+'.f')).read_text()
        for old, new in changes:
            if src.count(old) != 1:
                raise ValueError('Unexpected projection '+old)
            src = src.replace(old, new)
        name = unit+'_absorptive'
        (folder/(name+'.f')).write_text(src)
        subprocess.run([command[0], '-fPIC', '-ffixed-line-length-132', '-c', name+'.f', '-o', name+'.o'],
                       cwd=folder, check=True)
        command[command.index(unit+'.o')] = name+'.o'
    command[command.index('check')] = 'check_absorptive'
    subprocess.run(command, cwd=folder, check=True)


def compile_probe():
    name = 'ww'
    if 'Contributing diagrams generated: 4 Born, 196(+2) loops, 84 R2, 0 UV' not in Path('ww.log').read_text():
        raise ValueError('Unexpected generated loop counts')
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if not re.search(r'DATA IDEN/\s*4/', source) or not re.search(r'NCOMB\s*=\s*36\b', source):
        raise ValueError('Unexpected spin or color factors')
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
    shutil.copyfile(HERE/'virtual.f', folder/'check_sa.f')
    with Path(name+'.build').open('w') as build:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True, stdout=build,
                           stderr=subprocess.STDOUT)
    link_projection(folder)
    return folder


def scan(folder, p, mode, suffix, project=False, grid=None):
    card = Path('ww/Cards/MadLoopParams.dat')
    text = card.read_text()
    for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                           UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                           CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools='.TRUE.').items():
        text, n = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
        if n != 1:
            raise ValueError(key)
    card.write_text(text)
    card = Path('ww/Cards/param_card.dat')
    text = physical.set_card(card.read_text(), dict(p, lamWS=0.))
    card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+', r'\g<1>0.0', text))
    points = POINTS if grid is None else grid
    data = f'{len(points)} {len(points) if grid is None else 0}\n'
    data += ''.join(f'{e} {u}\n' for e, u in points)
    run = subprocess.run(['./check_absorptive' if project else './check'], cwd=folder, input=data, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path('ww-'+suffix+'.raw').write_text(run.stdout)
    run.check_returncode()
    return run.stdout


def coefficients(p, pole):
    """Compute fractional shifts for the independent Born coefficients."""
    mp = ct.mp
    R = mp.mpf
    e, w, z, h, mu2 = ct.parameters(p)
    de, dw, dz, dh, _ = ct.constants(p, pole)
    cw2 = w/z
    sw2 = 1-cw2
    dc = dw/w-dz/z
    ds = -cw2/sw2*dc

    def self_energy(s):
        value = R(0)
        for i, (up, down) in enumerate(ct.FAMILIES):
            nc = 3 if i < 3 else 1
            a, b = R(p[up])**2 if up else R(0), R(p[down])**2
            B, J, K = ct.moments(a, b, s, mu2, pole)
            value += nc*e**2/(16*mp.pi**2*sw2)*(2*s*(J-K)-a*B-(b-a)*J)
        return value

    if abs(self_energy(w)-dw) > R('1.e-30'):
        raise ValueError('Inconsistent W subtraction')
    # Two external vectors yield one copy of the residue variation.
    base = 2*de/e-mp.diff(self_energy, w)
    # Multipliers for photon, Z, Higgs, neutrino and the GC_68 part of Z.
    return {s: [float(x) for x in (base, base+dz/(s-z), base-ds+dh/(s-h), base-ds, dc-ds)]
            for s in {e*e for e, _ in POINTS}}


def rows(out, p):
    avg, hel, trees = {}, {}, {}
    for line in out.splitlines():
        if not line.startswith(('WTREE', 'WHELICITY', 'WAVERAGE')):
            continue
        kind, i, *row = line.split()
        e, u = POINTS[int(i)-1]
        if kind == 'WAVERAGE':
            if not abs(float(row[0])-p['MU_R']) <= 1.e-12:
                raise ValueError('Scale mismatch')
            key = (e, u)
            target = avg
            row = row[1:]
        else:
            a, b, c, d = map(int, row[:4])
            key = (e, u, a, b, 2*c, 2*d)
            row = row[4:]
            target = trees if kind == 'WTREE' else hel
        if target is not trees and row.pop() != '120':
            raise ValueError('MadLoop status at '+str(key))
        if (len(row) != (5 if target is trees else 4) or key in target or
                any(not math.isfinite(float(x)) for x in row)):
            raise ValueError('Bad row')
        target[key] = list(map(float, row))
    if len(avg) != 9 or len(hel) != 324 or hel.keys() != trees.keys():
        raise ValueError('Missing data')
    subtract = [coefficients(p, pole) for pole in (True, False)]
    results = {}
    for e, u in POINTS:
        keys = [k for k in hel if k[:2] == (e, u)]
        base = avg[e, u][0]
        if len(keys) != 36 or base <= 0:
            raise ValueError('Missing helicities')
        for k in keys:
            # The fifth projection is the part of the Z tree with GC_77
            # set to zero. Its fractional shift differs by dc - ds.
            B, V, P, D = hel[k]
            shifts = [2*math.fsum(c*w for c, w in zip(coeffs[e*e], trees[k])) for coeffs in subtract]
            if abs(math.fsum(trees[k][:4])-B) > 1.e-11*base:
                raise ValueError('Born projection')
            results[k] = [B, D, P, V, *shifts, P+shifts[0], V+shifts[1]]
        b, d, j, v, up, uf, _, _ = [math.fsum(x)/4 for x in zip(*(results[k] for k in keys))]
        B, V, P, D = avg[e, u]
        if max(abs(x-y) for x, y in zip([b, v, j, d], avg[e, u])) > 1.e-11*base:
            raise ValueError('Spin average')
        results[e, u] = [B, D, P, V, up, uf, P+up, V+uf]
    return results


def grid(orders):
    from numpy.polynomial.legendre import leggauss
    for order in orders:
        x, weights = leggauss(order)
        for E in (400., 500., 750.):
            for v, w in zip(x, weights):
                t = (1+v)/2
                yield order, E, 1-2*t**3, 3*w*t*t


def rates(folder, orders, prefix):
    # Integrate the native spin average. GET_AMP supplies only the
    # separate Born components for the input parameter variation.
    p = physical.inputs()
    points = list(grid(orders))
    nodes = [(e, u) for _, e, u, _ in points]
    shifts = [coefficients(p, pole) for pole in (True, False)]

    def integrated(mode):
        tag = prefix+'rate'+str(mode)
        if folder is None:
            out = Path('ww-'+tag+'.raw').read_text()
        else:
            out = scan(folder, p, mode, tag, grid=nodes)
        data = {}
        terms = {}
        for line in out.splitlines():
            match = re.match(r'^(WAVERAGE|WTREE)(.{3})(.+)', line)
            if not match:
                continue
            idx = int(match[2])-1
            row = match[3].split()
            if match[1] == 'WAVERAGE':
                mu, B, V, P, D, status = map(float, row)
                if (not all(map(math.isfinite, (mu, B, V, P, D))) or
                        status != 120 or abs(mu-p['MU_R']) > 1.e-12 or
                        B <= 0 or idx in data or abs(D) > 1.e-12*B):
                    raise ValueError('Invalid native spin average')
                data[idx] = [B, V, P]
            else:
                spin = tuple(map(int, row[:4]))
                weights = list(map(float, row[4:]))
                if (spin in terms.setdefault(idx, {}) or len(weights) != 5 or
                        not all(map(math.isfinite, weights))):
                    raise ValueError('Invalid tree decomposition')
                terms[idx][spin] = weights
        if len(data) != len(nodes) or data.keys() != terms.keys():
            raise ValueError('Incomplete angular grid')
        rates = {}
        for i, (order, E, u, w) in enumerate(points):
            B, V, P = data[i]
            if len(terms[i]) != 36:
                raise ValueError('Missing helicity')
            weights = [math.fsum(block)/4 for block in zip(*terms[i].values())]
            if abs(math.fsum(weights[:4])-B) > 1.e-11*B:
                raise ValueError('Disagreement with tree at '+str((E, u)))
            s = E*E
            uv, finite = [2*math.fsum(x*y for x, y in zip(coeff[s], weights))
                          for coeff in shifts]
            if abs(P+uv) > 1.e-11*B:
                raise ValueError('UV cancellation at '+str((E, u)))
            factor = 389379338*math.sqrt((s-4*p['MW']**2)/(s-4*p['Me']**2))/(32*math.pi*s)
            values = [B, V, finite, P+uv, V+finite, B+V+finite]
            if not all(map(math.isfinite, values)):
                raise ValueError('Invalid integrand')
            rates.setdefault((order, E), []).append([w*factor*x for x in values])
        return {key: [math.fsum(block) for block in zip(*contributions)]
                for key, contributions in rates.items()}

    direct = integrated(4)
    reverse = integrated(5)
    for key, values in sorted(direct.items()):
        if max(abs(a-b) for a, b in zip(values, reverse[key])) > 1.e-11*values[0]:
            raise ValueError('Reduction order changed integrated result')
    return direct


def save_rates(folder):
    data = rates(folder, (24, 48), '')
    data.update(rates(folder, (96,), 'fine-'))
    with Path('rates.csv').open('w') as dst:
        writer = csv.writer(dst, lineterminator='\n')
        writer.writerow('order energy born_pb bare_pb ct_pb uv_pb closed_pb sum_pb'.split())
        for key, values in sorted(data.items()):
            writer.writerow([*key, *values])
            if key[0] > 24:
                low = data[key[0]//2, key[1]]
                print('Order, energy', key, 'change in Born, closed, sum / Born',
                      [(values[k]-low[k])/values[0] for k in (0, 4, 5)])


def run(replay):
    folder = None if replay else compile_probe()
    with Path('averaged.csv').open('w') as averaged, Path('helicity.csv').open('w') as spin:
        writers = [csv.writer(f, lineterminator='\n') for f in (averaged, spin)]
        for i, writer in enumerate(writers):
            writer.writerow(('beam energy cosine '+('h1 h2 h3 h4 ' if i else '')+
                             'born double_pole bare_pole bare_finite ct_pole ct_finite '
                             'renormalized_pole finite imaginary').split())
        for beam in ('e', 'x'):
            p = closed.parameters(beam)

            def sample(suffix, mode=4, scale=1, project=False):
                params = dict(p, MU_R=p['MU_R']*scale)
                tag = beam+suffix
                if replay:
                    out = Path('ww-'+tag+'.raw').read_text()
                else:
                    out = scan(folder, params, mode, tag, project)
                return rows(out, params)

            data = sample('')
            rev = sample('-rev', mode=5)
            imag = sample('-imag', project=True)
            imagrev = sample('-rev-imag', mode=5, project=True)
            doubled = sample('-double', scale=2)
            errors = []
            if any(raw.keys() != data.keys() for raw in (rev, imag, imagrev, doubled)):
                raise ValueError('Inconsistent points')
            for key, row in sorted(data.items()):
                norm = data[key[:2]][0]
                # The on-shell subtractions and rational terms are real with
                # zero widths in this plane. Read only the finite projection.
                imaginary_part = imag[key][3]
                errors.append([abs(row[1])/norm, abs(row[6])/norm,
                               max(abs(x-y) for x, y in zip(row, rev[key]))/norm,
                               abs(imaginary_part-imagrev[key][3])/norm,
                               abs(doubled[key][3]-row[3]-math.log(4)*row[2])/norm,
                               abs(doubled[key][7]-row[7])/norm])
                if any(row[i] != imag[key][i] for i in (0, 1, 2)):
                    raise ValueError('Projection changed the tree or poles')
                writers[int(len(key) == 6)].writerow([beam, *key, *row, imaginary_part])
            worst = list(map(max, zip(*errors)))
            print(beam, 'double, single, reversed real and imaginary, scale bare and sum', worst)
            if max(worst) > 1.e-11:
                raise ValueError('Failed validation check')

    save_rates(folder)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse', action='store_true', help='reuse the generated standalone project')
    mode.add_argument('--replay', action='store_true', help='read the saved raw MadLoop results')
    args = parser.parse_args()
    if not (args.reuse or args.replay):
        pair.four.prepare(args.mg.resolve(), args.ufo.resolve())
        export()
    run(args.replay)
