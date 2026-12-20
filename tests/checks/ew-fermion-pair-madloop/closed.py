#!/usr/bin/env python3
"""Independent MadLoop fermion-bubble validation of massive pair production."""
import argparse
import csv
from math import isfinite
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-charged-pair-madloop'))
import physical
import subtraction as ct
pair = physical.pair

POINTS = [(e, u) for e in (400., 500., 750.) for u in (-.79, -.64, -.3, 0., .3, .64, .79)]


def parameters(beam):
    p = physical.inputs()
    if beam in ('m', 'l'):
        # Relabel charged leptons in both the open and closed lines.
        mass, yuk = {'m':('MM', 'ymm'), 'l':('MTA', 'ymtau')}[beam]
        p['Me'], p[mass] = p[mass], p['Me']
        p['yme'], p[yuk] = p[yuk], p['yme']
    elif beam == 'x':
        p['Me'] = p['yme'] = 35.
    elif beam != 'e':
        raise ValueError(beam)
    return p


def private_model(name):
    """Keep neutral fermion vertices and the corresponding native two-point R2s."""
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models')/('Closed'+name)
    dest.mkdir()
    for f in src.glob('*.py'):
        shutil.copyfile(f, dest/f.name)

    def part(key, end):
        path = dest/(key+'.py')
        data = path.read_text()
        path.write_text(data[:data.index(end)])

    part('particles', '# Wavefunction renormalization')
    part('CT_parameters', '# UV vertices')
    # Take the native R2 definitions and no UV counterterms. The stock
    # model's light-flavor renormalization is restricted to massless beams.
    source = (src/'CT_couplings.py').read_text()
    compiled = (src/'CT_vertices.py').read_text()
    keys = ['AA'] if name == 'photon' else ['AA', 'AZ', 'ZZ', 'HH', 'G0G0']
    keep = [compiled[:compiled.index('################')]]
    for key in keys:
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
    trees = (src/'vertices.py').read_text()
    bosons = ['A'] if name == 'photon' else ['A', 'Z', 'G0', 'H']
    retain = [trees[:trees.index('# ===')]]
    for block in re.findall(r'(?ms)^V_\d+ = Vertex\(.*?\}\)', trees):
        parts = re.findall(r'P\.(\w+)', block)
        if len(parts) == 3 and parts[-1] in bosons and 'L.FF' in block:
            retain.append(block)
    if len(retain)-1 != (9 if name == 'photon' else 39):
        raise ValueError('Unexpected vertices '+str(len(retain)-1))
    # The color line is a spectator. Represent a quark color trace by
    # three identical singlet flavors and restore the final color sum.
    # The native R2 coefficients already contain Ncol.
    partfile = dest/'particles.py'
    pieces = partfile.read_text().replace('color = 3,', 'color = 1,')
    original = list(retain[1:])
    for q in 'udscbt':
        start = pieces.index('\n'+q+' = Particle(')
        stop = pieces.index('.anti()', start)+len('.anti()')
        triplet = pieces[start:stop]
        for k in (1, 2):
            label = q+str(k)
            duplicate = re.sub(r'\b'+q+r'(?=\b|__tilde__)', label, triplet)
            duplicate = duplicate.replace('pdg_code = ', 'pdg_code = 98'+str(k))
            pieces += '\n'+duplicate+'\n'
            for block in original:
                if 'P.'+q+'__tilde__' in block:
                    duplicate = block.replace('P.'+q, 'P.'+label)
                    retain.append(re.sub(r'V_(\d+)', 'V_98'+str(k)+r'\g<1>', duplicate))
    partfile.write_text(pieces)
    (dest/'vertices.py').write_text('\n'.join(retain).replace('Identity(1,2)', '1')+'\n')


def export():
    for name in ('photon', 'neutral'):
        private_model(name)
        pair.generate(name, ['import model Closed'+name+'-full',
                      'generate e- e+ > t t~ [virt=QED] --loop_filter=n==2'])


def compile_probe(name):
    expected = {'photon':'1 Born, 9(+12) loops, 9 R2, 0 UV',
                'neutral':'4 Born, 145(+194) loops, 57 R2, 0 UV'}
    if 'Contributing diagrams generated: '+expected[name] not in Path(name+'.log').read_text():
        raise ValueError('Unexpected loop counts for '+name)
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    if not re.search(r'DATA IDEN/\s*4/', (folder/'loop_matrix.f').read_text()):
        raise ValueError('Unexpected incoming spin average')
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
    return folder


def scan(folder, p, mode):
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
    text = physical.set_card(card.read_text(), dict(p, lamWS=0.))
    card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+', r'\g<1>0.0', text))
    data = ''.join(f'{e} {u}\n' for e, u in POINTS)
    run = subprocess.run(['./check'], cwd=folder, input=data, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f"{name}-{p['Me']}-{mode}.raw").write_text(run.stdout)
    run.check_returncode()
    rows = [list(map(float, line.split()[1:])) for line in run.stdout.splitlines() if line.startswith('CLOSED')]
    if len(rows) != len(POINTS):
        raise ValueError('Missing virtual results')
    results=[]
    for (e, u), (mu, b, finite, single, double, status) in zip(POINTS, rows):
        if (status != 120 or mu != p['MU_R'] or b <= 0 or
                not all(map(isfinite, (b, double, single, finite)))):
            raise ValueError(f'At {e} and {u} status {status}, born {b}, scale {mu}')
        results.append([e, u, mu, 3*b, 3*double, 3*single, 3*finite])
    return results


def verify_scale(folder, name, p, rows):
    other = dict(p, MU_R=2*p['MU_R'])
    shifted = scan(folder, other, 4)
    ct1 = [ct.constants(p, pole) for pole in (True, False)]
    ct2 = [ct.constants(other, pole) for pole in (True, False)]
    residual = 0.
    for original, new in zip(rows, shifted):
        energy, u, _, born = original[:4]
        f1 = ct.tree_and_ct(p, energy, u, name == 'neutral', ct1)[-1]
        f2 = ct.tree_and_ct(other, energy, u, name == 'neutral', ct2)[-1]
        residual = max(residual, abs((original[-1]+f1)-(new[-1]+f2))/born)
    print(name, 'beam mass', p['Me'], 'scale change/Born', residual, flush=True)
    if residual > 5.e-12:
        raise ValueError('Scale dependence in subtracted result')


def run():
    for name in ('photon', 'neutral'):
        folder = compile_probe(name)
        with open(name+'.csv', 'w') as out:
            writer = csv.writer(out, lineterminator='\n')
            writer.writerow('channel energy costheta mu born double_pole bare_pole bare_finite '
                            'ct_pole ct_finite renormalized_pole finite'.split())
            for beam in 'emlx':
                p = parameters(beam)
                constants = [ct.constants(p, pole) for pole in (True, False)]
                rows = scan(folder, p, 4)
                reversed_rows = scan(folder, p, 5)
                if beam in ('e', 'x'):
                    # Changing the auxiliary scale shifts both terms. Their
                    # sum must stay fixed for real on-shell input parameters.
                    verify_scale(folder, name, p, rows)
                residuals = []
                checks = {E:ct.neutral_bubbles(p, E) for E in (400., 500., 750.)} if name == 'neutral' else {}
                for row, reverse in zip(rows, reversed_rows):
                    E, u, mu, b, d, pole, finite=row
                    born, ctpole, ctfinite = ct.tree_and_ct(p, E, u, name == 'neutral', constants)
                    writer.writerow([beam+'t', *row, ctpole, ctfinite, pole+ctpole, finite+ctfinite])
                    if name == 'neutral':
                        control = ct.neutral_control(p, E, u, constants[1], checks[E])
                    else:
                        control = ct.photon_control(p, E)*b
                    residuals.append([abs(b-born)/b, abs(d)/b, abs(pole+ctpole)/b,
                                      abs((finite+ctfinite)-control)/b,
                                      max(abs(x-y)/b for x, y in zip(row[3:], reverse[3:]))])
                worst = list(map(max, zip(*residuals)))
                print(name, beam, 'Born, double, single, finite, reversed', worst, flush=True)
                if max(worst) > 5.e-12:
                    raise ValueError('Failed independent control calculation')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mg', type=Path)
    p.add_argument('ufo', type=Path)
    p.add_argument('--reuse', action='store_true')
    args = p.parse_args()
    if not args.reuse:
        pair.four.prepare(args.mg.resolve(), args.ufo.resolve())
        export()

    run()
