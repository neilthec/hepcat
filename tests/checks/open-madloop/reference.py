"""Reproduce the open-quark-line references with MG5_aMC alone."""
from contextlib import contextmanager
import csv
from math import isfinite, log, pi
import os
from pathlib import Path
import re
from struct import pack, unpack
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent / 'sm-current-madloop'))
from compare import prepare  # Local MG installation copy and build configuration only


# Process, standalone folder suffix and initial spin divisor.
DECAYS = {'hbb': ('h > b b~', 'h_bbx', 1),
          'zbb': ('z > b b~', 'z_bbx', 3),
          'zuu': ('z > u u~', 'z_uux', 3)}
SCATTER = {'eett': ('e+ e- > t t~', 'epem_ttx', 4)}
GLUON = {'zuug': ('z > u u~ g', 'z_uuxg', 3)}
REAL = {'hbbg': ('h > b b~ g', 'h_bbxg', 1),
        'zbbg': ('z > b b~ g', 'z_bbxg', 3)}

COLUMNS = 'mu alpha_s born raw_double raw_single raw_finite double single finite'
RATIOS = (0.5, 1., 2.)
BOTTOMS = (4.7, 20., 38.)
MZ, MH, MT = 91.188, 125., 173.
ALPHAS = 0.118


def card_bottom(text, mass):
    """Vary the kinematic and Yukawa mass together in either MG card."""
    for label in ('MB', 'ymb'):
        text, n = re.subn(r'(?m)^( +5 +)\S+( +# ' + label + r' *)$',
                          lambda m: m[1] + f'{mass:.10e}' + m[2], text)
        if n != 1:
            raise ValueError('Missing parameter ' + label)
    return text


def generate(processes, name, model='loop_sm-no_widths'):
    print('Generating', name, flush=True)
    commands = ['set automatic_html_opening False', 'set auto_update 0',
                'set nb_core 1', 'set output_dependencies external',
                'set ninja None', 'set collier None', 'set gauge Feynman',
                'import model ' + model]
    order = '' if name == 'real' else ' [virt=QCD]'
    for i, (process, _, _) in enumerate(processes.values()):
        commands.append(('add process ' if i else 'generate ') + process + order)
    commands.extend(['output standalone ' + name + ' -f', 'quit'])
    script = Path(name + '.mg5')
    script.write_text('\n'.join(commands) + '\n')
    with Path(name + '.log').open('w') as out:
        subprocess.run(['MG/bin/mg5_aMC', script.name], check=True,
                       stdout=out, stderr=subprocess.STDOUT)
    if name == 'real':
        return
    card = Path(name, 'Cards/MadLoopParams.dat')
    text = re.sub(r'(?m)^(#\w+\n)!', r'\1', card.read_text())
    for key, value in [('MLReductionLib', '1'), ('HelicityFilterLevel', '0'),
                       ('UseLoopFilter', '.FALSE.'), ('CTModeInit', '1'),
                       ('CTModeRun', '4'), ('WriteOutFilters', '.FALSE.')]:
        text, n = re.subn(r'(?m)^#' + key + '\n.*$', '#' + key + '\n' + value, text)
        if n != 1:
            raise RuntimeError('Missing MadLoop parameter ' + key)
    card.write_text(text)


def setup(mg):
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1')
    if mg:
        prepare(Path(mg).resolve(strict=True))
        generate(DECAYS, 'decays')
        generate(SCATTER, 'scatter')
        # Keep the heavy top in the loop and decouple it in alpha_s.
        model = Path('MG/models/loop_sm')
        restricted = card_bottom((model / 'restrict_no_widths.dat').read_text(), 0.)
        (model / 'restrict_5fzero.dat').write_text(restricted)
        generate(GLUON, 'jet', 'loop_sm-5fzero')
        generate(REAL, 'real')
    elif not all(Path(group, 'SubProcesses').is_dir()
                 for group in ('decays', 'scatter', 'jet', 'real')):
        raise ValueError('Supply the MG5 path from an empty working directory')


def build(group, channel, info, template, legs=4):
    print('Checking', channel, flush=True)
    _, suffix, spins = info
    folder, = Path(group, 'SubProcesses').glob('P*_' + suffix)
    if group == 'real':
        source = (folder / 'matrix.f').read_text()
        prefix = ''
    else:
        source = (folder / 'loop_matrix.f').read_text()
        prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES', source)[1]
    if not re.search(r'DATA IDEN/\s*' + str(spins) + '/', source):
        raise ValueError('Unexpected spin average')
    driver = (HERE / template).read_text().replace('@PREFIX@', prefix).replace('@N@', str(legs))
    (folder / 'check_sa.f').write_text(driver)
    with Path(channel + '.build').open('w') as out:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=out, stderr=subprocess.STDOUT)
    return folder


def sample(folder, label, data):
    run = subprocess.run(['./check'], cwd=folder, input=' '.join(map(str, data)) + '\n',
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(label + '.raw').write_text(run.stdout)
    run.check_returncode()
    line, = (x for x in run.stdout.splitlines() if x.startswith('RESULT'))
    values = list(map(float, line.split()[1:]))
    if not all(map(isfinite, values)):
        raise ValueError('Nonfinite result in ' + label + ' ' + line)
    return values


def virtual_sample(folder, label, data):
    """Run both forced modes and retain both independent native results."""
    card = folder.parents[1] / 'Cards/MadLoopParams.dat'
    quad = card.read_text()
    if '#CTModeRun\n4\n' not in quad:
        raise ValueError('Expected the quad precision card')
    high = sample(folder, label, data)
    try:
        card.write_text(quad.replace('#CTModeRun\n4\n', '#CTModeRun\n1\n'))
        low = sample(folder, label + '-dp', data)
    finally:
        card.write_text(quad)
    if high.pop() != 120 or low.pop() != 110:
        raise ValueError('Unexpected MadLoop return code in ' + label)
    if len(high) != 7 or len(low) != 7:
        raise ValueError('Incomplete MadLoop result in ' + label)
    differences = [abs(x-y) / max(1., abs(x)) for x, y in zip(high, low)]
    # This guard concerns the two MadLoop modes only. See the separate
    # replay of the generated MP_REGLOG for a more precise comparison.
    if max(differences) > 1.e-7:
        raise ValueError(f'Double and quad precision differ in {label}: {differences}')
    return low, high


def row(writer, key, values, scale, cf):
    mu, alpha_s, born, finite, single, double = values
    if born <= 0 or abs(mu-scale) > 1e-11 or abs(alpha_s-ALPHAS) > 1e-14:
        raise ValueError(f'MadLoop input mismatch for {key}')
    norm = born * alpha_s * cf / (2*pi)
    writer.writerow([*key, mu, alpha_s, born, double, single, finite,
                     double/norm, single/norm, finite/norm])


def virtual(replay=False):
    # Only native MadLoop results go into the comparison table.
    rows = []
    for group, entries in [('decays', DECAYS), ('scatter', SCATTER)]:
        card = Path(group, 'Cards/param_card.dat')
        base = card.read_text()
        for channel, info in entries.items():
            folder = build(group, channel, info, 'scan.f', 4 if channel == 'eett' else 3)
            if channel == 'eett':
                points = [(MT, 380., -.6), (MT, 500., .3), (MT, 1000., .8)]
            elif channel == 'zuu':
                points = [(0., MZ, .6)]
            else:
                points = [(m, MH if channel == 'hbb' else MZ, .6) for m in BOTTOMS]
            try:
                for mass, energy, cosine in points:
                    if channel.endswith('bb'):
                        card.write_text(card_bottom(base, mass))
                    for ratio in RATIOS:
                        label = f'{channel}-{mass}-{energy}-{ratio}' + ('-kind16' if replay else '')
                        dp, qp = virtual_sample(folder, label, (ratio, energy, cosine))
                        if any(abs(x[0]-mass) > 1.e-12 for x in (dp, qp)):
                            raise ValueError('Unexpected quark mass in ' + label)
                        rows.append(([channel, mass, energy, cosine], energy*ratio, dp[1:], qp[1:]))
            finally:
                card.write_text(base)
    if replay:
        return rows
    with Path('virtual.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(('channel mass energy cosine ' + COLUMNS).split())
        for key, scale, dp, qp in rows:
            row(writer, key, dp, scale, 4./3)
    return rows


@contextmanager
def preserve_kind(group):
    """Change only two conversions in a generated, local MP_REGLOG and restore it."""
    model = Path(group, 'Source/MODEL')
    path = model / 'model_functions.f'
    if not path.resolve().is_relative_to(Path.cwd()):
        raise ValueError('Expected a local generated Fortran file')
    original = path.read_text()
    start = original.index('COMPLEX*32 FUNCTION MP_REGLOG(')
    end = original.index('COMPLEX*32 FUNCTION MP_REGLOGP(', start)
    section = original[start:end]
    for args in ('REAL(ARG,KIND=16),0.0E0_16', '0.0E0_16,IMAGPART(ARG)'):
        if section.count('ARG=CMPLX(' + args + ')') != 1:
            raise ValueError('Unexpected MP_REGLOG version')
        section = section.replace('ARG=CMPLX(' + args + ')', 'ARG=CMPLX(' + args + ',KIND=16)')

    def rebuild(text):
        path.write_text(text)
        subprocess.run(['make', '-j1'], cwd=model, check=True, stdout=subprocess.DEVNULL)

    try:
        rebuild(original[:start] + section + original[end:])
        yield
    finally:
        rebuild(original)


def precision(native):
    """Diagnose the massive finite terms. This file is separate from the oracle."""
    with preserve_kind('decays'), preserve_kind('scatter'):
        replay = virtual(replay=True)

    def normalized(values):
        _, alpha_s, born, finite, single, double = values
        norm = alpha_s * born * (4./3) / (2*pi)
        return [x/norm for x in (finite, single, double)]

    if len(native) != len(replay):
        raise ValueError('Incomplete replay')
    worst = [0., 0., 0.]
    with Path('precision.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow('channel mass energy cosine mu finite_double finite_quad '
                        'finite_quad_kind16 observed_shift predicted_shift'.split())
        for (key, scale, dp, qp), (check, scale2, dp2, fixed) in zip(native, replay):
            if key != check or scale != scale2 or dp != dp2:
                raise ValueError('Inconsistent precision replay')
            channel, mass, _, _ = key
            low, high, replayed = map(normalized, (dp, qp, fixed))
            worst = [max(x, abs(a-b)) for x, a, b in zip(worst, low, replayed)]
            observed = high[0]-replayed[0]
            predicted = 0.
            if mass:
                r = (mass/scale)**2
                single, = unpack('f', pack('f', r))
                predicted = (6. if channel == 'hbb' else 3.) * log(single/r)
            if abs(observed-predicted) > 1.e-10:
                raise ValueError('Unexpected finite shift')
            writer.writerow([*key, scale, low[0], high[0], replayed[0], observed, predicted])
    print('Maximum absolute DP vs KIND=16 replay errors (finite, single, double)', worst)
    if max(worst) > 1.e-9:
        raise ValueError('Precision check failed')

def jet():
    folder = build('jet', 'zuug', GLUON['zuug'], 'jet.f')
    with Path('gluon.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(('s12 s13 s23 ' + COLUMNS).split())
        for a, b in [(.2, .3), (.1, .2), (.5, .3)]:
            for ratio in RATIOS:
                _, raw = virtual_sample(folder, f'zuug-{a}-{b}-{ratio}', (ratio, a, b))
                if abs(raw[0]-MZ) > 1.e-12:
                    raise ValueError('Unexpected Z mass')
                key = [f*raw[0]**2 for f in (a, b, 1-a-b)]
                row(writer, key, raw[1:], raw[0]*ratio, 1.)


def real():
    card = Path('real/Cards/param_card.dat')
    base = card.read_text()
    with Path('real.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow('channel mass energy s13 s23 alpha_s born'.split())
        for channel, info in REAL.items():
            folder = build('real', channel, info, 'real.f')
            try:
                for m in BOTTOMS:
                    card.write_text(card_bottom(base, m))
                    for a, b in [(.12, .08), (.04, .06), (.09, .13)]:
                        mass, energy, alpha_s, born = sample(folder, f'{channel}-{m}-{a}-{b}', (a, b))
                        if (abs(mass-m) > 1.e-12 or abs(alpha_s-ALPHAS) > 1.e-14 or born <= 0
                                or abs(energy-(MH if channel == 'hbbg' else MZ)) > 1.e-12):
                            raise ValueError('Invalid real emission result')
                        writer.writerow([channel, m, energy, a*energy**2, b*energy**2, alpha_s, born])
            finally:
                card.write_text(base)


if __name__ == '__main__':
    if len(sys.argv) > 2:
        raise SystemExit('Usage: python3 reference.py [path-to-MG5]')
    setup(sys.argv[1] if len(sys.argv) > 1 else None)
    native = virtual()
    precision(native)
    jet()
    real()
