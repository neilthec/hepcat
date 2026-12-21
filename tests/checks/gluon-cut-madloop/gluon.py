#!/usr/bin/env python3
"""MadLoop conventional and background-field gluon bubbles between two quark currents."""
import argparse
import csv
from math import isfinite, log, pi
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'gluon-quark-vacuum-madloop'))
import vacuum

PROCESSES = {'annihilation': 'u u~ > d d~', 'scattering': 'u d > u d'}


def export(model, label, pdg):
    for channel, process in PROCESSES.items():
        mask = (f'(n==2)*(struct_pdgs.count({pdg})==2)*'
                '((loop_pdgs.count(21)==2)+(loop_pdgs.count(9000005)==2))')
        vacuum.physical.pair.generate(label+'_'+channel, ['import model '+model+'-full',
            f'generate {process} QED=0 [virt=QCD] --loop_filter={mask}'])
        print('Generated', label, channel, flush=True)


def conventional(mg, ufo):
    vacuum.physical.pair.four.prepare(mg.resolve(), ufo.resolve())
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models/StrongGauge')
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
    export('StrongGauge', 'ordinary', 21)


def tagged(background):
    """Reserve a distinct adjoint species for the two currents on the loop."""
    label = 'background' if background else 'control'
    model = 'Bifield'+label
    src = Path('MG/models/StrongGauge')
    dest = Path('MG/models')/model
    dest.mkdir()
    for f in src.glob('*.py'):
        shutil.copyfile(f, dest/f.name)
    path = dest/'particles.py'
    particles = path.read_text()
    probe = particles[particles.index('G = Particle(pdg_code = 21,'):particles.index('ghA = Particle(')]
    probe = probe.replace('G = Particle(pdg_code = 21,', 'JB = Particle(pdg_code = 9000221,')
    path.write_text(particles+'\n'+probe.replace("'G'", "'JB'"))
    path = dest/'vertices.py'
    data = path.read_text()
    # Mark the background leg first in the gluon current, third in
    # the ghost and quark currents. Keep the original color factors.
    data = data.replace('[ P.G, P.G, P.G ]', '[ P.JB, P.G, P.G ]')
    data = data.replace('[ P.ghG, P.ghG__tilde__, P.G ]', '[ P.ghG, P.ghG__tilde__, P.JB ]')
    for q in ('u', 'd'):
        data = data.replace(f'[ P.{q}__tilde__, P.{q}, P.G ]',
                            f'[ P.{q}__tilde__, P.{q}, P.JB ]')
    if data.count('P.JB') != 4:
        raise ValueError('Unexpected strong vertices')
    if background:
        # The coupling and color factor are unchanged. Only the two
        # tree currents on the massless loop change.
        data = data.replace('[ L.VVV1 ]', '[ L.VVV91 ]', 1)
        data = data.replace('[ L.UUV1 ]', '[ L.UUV91 ]', 1)
        with (dest/'lorentz.py').open('a') as extra:
            extra.write("""
VVV91 = Lorentz(name = 'VVV91', spins = [3,3,3],
    structure = '2*P(3,1)*Metric(1,2)-2*P(2,1)*Metric(1,3)+P(1,2)*Metric(2,3)-P(1,3)*Metric(2,3)')
UUV91 = Lorentz(name = 'UUV91', spins = [1,1,3], structure = 'P(3,2)-P(3,1)')
""")
    path.write_text(data)
    path = dest/'CT_vertices.py'
    vertices = path.read_text()
    # The background rational term is evaluated separately.
    first = vertices[:vertices.index('################')]
    if not background:
        start = vertices.index('V_R2GG = CTVertex(')
        vertex = vertices[start:vertices.index("type = 'R2')", start)+len("type = 'R2')")]
        first += vertex.replace('[ P.G, P.G ]', '[ P.JB, P.JB ]')
    path.write_text(first+'\n')
    export(model, label, 9000221)


def compile_probe(name, channel, background):
    r2 = int(not background)
    expected = f'1 Born, 2 loops, {r2} R2, 0 UV'
    if 'Contributing diagrams generated: '+expected not in Path(name+'.log').read_text():
        raise ValueError('Unexpected loop content for '+name)
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    calls = (folder/'coef_construction_1.f').read_text()
    if ('Process: '+PROCESSES[channel]+' QED=0' not in source or
            not re.search(r'DATA IDEN/\s*36/', source) or not re.search(r'NCOMB\s*=\s*16\b', source)):
        raise ValueError('Unexpected tree process, color or spin average')
    for stem in ('VVV', 'UUV'):
        if calls.count('CALL '+stem+('91L' if background else '1L')) != 2:
            raise ValueError('Unexpected number of calls for '+stem)
    if not background and 'R2_GGG_1,R2_GGG_2' not in (folder/'helas_calls_ampb_1.f').read_text():
        raise ValueError('Missing conventional local term')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.o').unlink(missing_ok=True)
    probe = (vacuum.HERE/'vacuum.f').read_text().replace('@MASS@', '0D0')
    probe = probe.replace('@TIMELIKE@', '.FALSE.' if channel == 'scattering' else '.TRUE.')
    (folder/'check_sa.f').write_text(probe)
    with Path(name+'.build').open('w') as log:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True,
                           stdout=log, stderr=subprocess.STDOUT)
    vacuum.phase_probe(name, folder)
    return folder


def scan(name, folder, channel, tag, phase, mode, scale):
    values = vacuum.parameters('b', 'b', scale)
    raw = Path(name+'-'+tag+('-phase' if phase else '')+'.raw')
    if folder:
        vacuum.run(name, folder, values, mode, phase, raw)
    lines = [l.split() for l in raw.read_text().splitlines() if l.startswith('VACUUM')]
    if len(lines) != len(vacuum.SAMPLES):
        raise ValueError('Missing points in '+str(raw))
    rows = []
    u, d = values['MU'], values['MD']
    for i, ((e, c), line) in enumerate(zip(vacuum.SAMPLES, lines), 1):
        marker, index, *record, status = line
        if status != '120' or int(index) != i or len(record) != 12:
            raise ValueError('Unexpected MadLoop status or data shape')
        if not all(map(isfinite, map(float, record))):
            raise ValueError('Nonfinite output')
        a, b, g, h, mass, q2, mu, alpha_s, B, V, P, D = map(float, record)
        if channel == 'scattering':
            masses = [u, d, u, d]
            target = -(e*e-(u+d)**2)*(e*e-(u-d)**2)*(1-c)/(2*e*e)
        else:
            masses, target = [u, u, d, d], e*e
        for actual, expected in zip((a, b, g, h, mass, q2, mu, alpha_s),
                                    [*masses, 0., target, values['MU_R'], values['aS']]):
            if abs(actual-expected) > 1.e-13*abs(expected):
                raise ValueError(f'Unexpected input {actual} vs {expected}')
        if B <= 0:
            raise ValueError('Nonpositive Born')
        rows.append((q2, B, D, P, V))
    return rows


def sample(label, channel, replay):
    name = label+'_'+channel
    folder = None if replay else compile_probe(name, channel, label == 'background')
    data = {}
    for phase in (False, True):
        for tag, mode, scale in [('central', 4, 1), ('reverse', 5, 1), ('scale', 4, 2)]:
            data[tag, phase] = scan(name, folder, channel, tag, phase, mode, scale)
    rows, errors = [], []
    for i in range(len(vacuum.SAMPLES)):
        q2, B, D, P, V = data['central', False][i]
        _, _, imag_D, imag_P, imag_V = data['central', True][i]
        errors.append(max(abs(D), abs(imag_D), abs(imag_P))/B)
        for phase in (False, True):
            point = data['central', phase][i]
            if point[:2] != (q2, B):
                raise ValueError('Absorptive probe changed the kinematics or Born')
            for tag in ('reverse', 'scale'):
                expected = list(point)
                if tag == 'scale':
                    expected[4] += log(4)*point[3]
                errors.append(max(abs(x-y)/B for x, y in zip(data[tag, phase][i], expected)))
        if q2 < 0:
            errors.append(abs(imag_V)/B)
        rows.append((q2, B, P, V, imag_V))
    print(name, 'largest normalized control residual', max(errors), flush=True)
    if max(errors) > 1.e-10:
        raise ValueError('Failed analyticity, reversal or scale check')
    return rows


def write_table(replay):
    values = vacuum.parameters('b', 'b')
    mu, alpha = values['MU_R'], values['aS']
    with open('gauge.csv', 'w') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(('channel energy cosine q2 mu alpha_s born ordinary_pole ordinary_re ordinary_im '
                         'background_pole background_raw trace_shift background_re background_im').split())
        for channel in PROCESSES:
            ordinary, control, background = [sample(label, channel, replay)
                for label in ('ordinary', 'control', 'background')]
            for (e, c), direct, check, other in zip(vacuum.SAMPLES, ordinary, control, background):
                q2, B, P, V, I = direct
                if other[:2] != (q2, B) or max(abs(x-y) for x,y in zip(direct, check)) > 1.e-12*B:
                    raise ValueError('Tagged current changed the Born or conventional result')
                _, _, PB, VB, IB = other
                # The 4-D spin trace in the gluon loop gives 4 rather
                # than D. Its correction multiplies a UV tensor pole.
                CA = 3
                trace = 2*B*CA*alpha/(4*pi)/3
                writer.writerow([channel, e, c, q2, mu, alpha, B, P, V, I, PB, VB, trace, VB+trace, IB])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse', action='store_true', help='use existing MadLoop exports')
    mode.add_argument('--replay', action='store_true', help='read saved raw output')
    args = parser.parse_args()
    if not (args.reuse or args.replay):
        conventional(args.mg, args.ufo)
        tagged(False)
        tagged(True)
    write_table(args.replay)


if __name__ == '__main__':
    main()
