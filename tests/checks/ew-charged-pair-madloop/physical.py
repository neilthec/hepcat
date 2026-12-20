#!/usr/bin/env python3
"""Generate independent e- e+ > t t~ (+ photon) data with model 1 inputs."""
import argparse
import csv
from math import acosh, isclose, isfinite, pi, sqrt
import os
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
import charged

pair = charged.pair
POINTS = [(e, u) for e in charged.ENERGIES for u in (-.64, .3, .79)]


def inputs():
    raw = (HERE.parents[2] / 'models/vars1.mdl').read_text()
    values = {k.strip(): float(x) for k, x, *_ in
              (line.split('|') for line in raw.splitlines()[3:] if '|' in line)}
    masses = 'Md Mu Ms Mc Mb Mtp Me Mm Ml'.split()
    poles = 'MD MU MS MC MB MT Me MM MTA'.split()
    yukawa = 'ymdo ymup yms ymc ymb ymt yme ymm ymtau'.split()
    pars = {k: values[m] for m, p, y in zip(masses, poles, yukawa) for k in (p, y)}
    mz = values['MW']/sqrt(1-values['SW']**2)
    pars.update(MW=values['MW'], MZ=mz, MH=values['Mh'], MU_R=mz,
                aEWM1=4*pi/values['EE']**2, epsUV=1., epsIR=1.)
    return pars


def set_card(card, values):
    # MG's Fortran LHA reader accepts a maximum of 20 characters.
    for key, value in values.items():
        if len(repr(value)) > 20:
            raise ValueError('Parameter is too long for the MG reader')
        pattern = r'(?m)^( +\d+ +)\S+( +# '+key+r' *)$'
        card, count = re.subn(pattern, lambda m: m[1]+repr(value)+m[2], card)
        if count != 1:
            raise ValueError('Expected one card parameter '+key)
    return card


def export():
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model/'restrict_with_b_mass_no_widths.dat').read_text()
    (model/'restrict_physical.dat').write_text(set_card(card, dict(inputs(), epsIR=1.234, epsUV=1.123)))
    for name, final in (('born', ''), ('radiation', ' a'), ('virtual', ' [virt=QED]')):
        pair.generate('physical_'+name, ['import model loop_qcd_qed_sm-physical',
                                        'generate e- e+ > t t~'+final])
        print('Generated', name, flush=True)


def compile_probe(name, driver):
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    card = Path(name, 'Cards/param_card.dat')
    text = card.read_text()
    values = inputs()
    if name != 'physical_virtual':
        del values['MU_R']
    text = set_card(text, values)
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    card.write_text(text)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    return folder


def trees():
    folder = compile_probe('physical_born', (HERE/'born.f').read_text())
    source = (folder/'matrix.f').read_text()
    if ('NGRAPHS=4)' not in source or 'MDL_MH' not in source or 'MDL_ME' not in source
            or 'DATA IDEN/ 4/' not in source):
        raise ValueError('Missing scalar or lepton mass in Born process')
    points = POINTS
    run = subprocess.run(['./check'], cwd=folder, input=''.join(f'{e} {u}\n' for e, u in points),
                         check=True, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    values = [float(line.split()[1]) for line in run.stdout.splitlines() if line.startswith('RBORN')]
    if len(values) != len(points) or not all(isfinite(x) and x > 0 for x in values):
        raise ValueError('Invalid Born result')
    with Path('physical_born.csv').open('w') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow('channel energy costheta born'.split())
        for point, value in zip(points, values):
            out.writerow(['et', *point, value])
    folder = compile_probe('physical_radiation', (HERE/'real.f').read_text().replace('@HALF@', '8'))
    source = (folder/'matrix.f').read_text()
    calls = re.findall(r'CALL FFV1_[12]\(W\(1,(\d)\),W\(1,5\),|CALL FF[VS].*?,AMP\((\d+)\)\)', source)
    labels = [leg or 'A'+idx for leg, idx in calls]
    if ('Process: e- e+ > t t~ a' not in source or 'NCOLOR=1)' not in source
            or 'NCOMB=32)' not in source or 'NGRAPHS=16)' not in source
            or 'MDL_ME' not in source or 'MDL_MH' not in source
            or labels != '3 A1 A2 A3 A4 4 A5 A6 A7 A8 1 A9 A10 A11 A12 2 A13 A14 A15 A16'.split()):
        raise ValueError('Unexpected MadGraph photon matrix structure')
    points = charged.sample_points()
    with Path('physical_real.csv').open('w') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow('channel energy r c z phi total isr fsr interference'.split())
        for point, value in zip(points, charged.evaluate(folder, points)):
            out.writerow(['et', *point, *value])
    masses = inputs()
    with Path('physical_hard.csv').open('w') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow('channel energy order nphi total isr fsr interference'.split())
        for e in charged.ENERGIES:
            result = charged.hard(folder, e, 12, 8, masses['Me'], masses['MT'])
            out.writerow(['et', e, 12, 8, *result])
    return values


def pair_pole(energy, u):
    """Universal soft pole with all four legs massive."""
    def velocity_integral(cosh):
        return acosh(cosh)/sqrt(1-1/cosh**2)
    pars = inputs()
    a, b = pars['Me'], pars['MT']
    s = energy**2
    bi, bf = sqrt(1-4*a*a/s), sqrt(1-4*b*b/s)
    qi, qf = -1, 2/3
    initial = velocity_integral(s/(2*a*a)-1)
    final = velocity_integral(s/(2*b*b)-1)
    cross = velocity_integral(s/(4*a*b)*(1-bi*bf*u))-velocity_integral(s/(4*a*b)*(1+bi*bf*u))
    return (2*qi**2*(initial-1)+2*qf**2*(final-1)+4*qi*qf*cross)/(2*pi*pars['aEWM1'])


def virtual_probe():
    log = Path('physical_virtual.log').read_text()
    if 'QCD=0' not in log or '4 Born, 391(+3) loops, 80 R2, 36 UV' not in log:
        raise ValueError('Unexpected electroweak content in physical_virtual.log')
    folder, = Path('physical_virtual/SubProcesses').glob('P*_*')
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    return compile_probe('physical_virtual', (HERE/'virtual.f').read_text())


def run_virtual(folder, mode, threshold, tag=""):
    params = Path('physical_virtual/Cards/MadLoopParams.dat')
    text = params.read_text()
    for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                           UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                           CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools='.TRUE.').items():
        text, n = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
        if n != 1:
            raise ValueError('Expected one '+key)
    params.write_text(text)
    points = POINTS
    data = str(threshold)+'\n'+''.join(f'{e} {u}\n' for e, u in points)
    run = subprocess.run(['./check'], cwd=folder, input=data,
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f'physical_virtual-{mode}-{threshold}{tag}.raw').write_text(run.stdout)
    run.check_returncode()
    rows = [list(map(float, line.split()[1:])) for line in run.stdout.splitlines() if line.startswith('VIRTUAL')]
    if len(rows) != len(points):
        raise ValueError('Missing virtual results')
    return rows


DIAGNOSTIC_COLUMNS = (
    'channel energy costheta mu ct_mode olo_threshold status born '
    'double_pole single_pole finite expected_single single_minus_expected '
    'reduced_residual angular_delta expected_angular_delta angular_residual'.split()
)


def pole_rows(folder, reference, mode, threshold, tag=''):
    unit = 1/(2*pi*inputs()['aEWM1'])
    rows = run_virtual(folder, mode, threshold, tag)
    central = {e: row[3]/row[1] for (e, u), row in zip(POINTS, rows) if u == .3}
    for (e, u), row, b in zip(POINTS, rows, reference):
        mu, born, finite, single, double, status = row
        if (mu != inputs()['MZ'] or status != 120 or not all(map(isfinite, row))
                or not isclose(born, b, rel_tol=2.e-12)):
            raise ValueError('Invalid diagnostic result '+str(row))
        target = pair_pole(e, u)
        residual = single - born*target
        observed = (single/born-central[e])/unit
        predicted = (target-pair_pole(e, .3))/unit
        yield ['et', e, u, mu, mode, threshold, int(status), born, double, single,
               finite, born*target, residual, residual/(unit*born), observed,
               predicted, observed-predicted]


def diagnostics(reference):
    folder = virtual_probe()
    with Path('physical_virtual_diagnostic.csv').open('w') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow(DIAGNOSTIC_COLUMNS)
        for mode, threshold in ((4, 1.e-6), (4, 1.e-9), (5, 1.e-9), (4, 1.e-8)):
            out.writerows(pole_rows(folder, reference, mode, threshold))

    # Vary only light spectator masses and their Yukawa inputs. The
    # external masses, Born process and soft expectation stay unchanged.
    card = Path('physical_virtual/Cards/param_card.dat')
    original = card.read_text()
    parameters = inputs()
    light = 'MM MTA MD MU MS MC ymm ymtau ymdo ymup yms ymc'.split()
    try:
        with Path('light_mass_diagnostic.csv').open('w') as stream:
            out = csv.writer(stream, lineterminator='\n')
            out.writerow(['mass_factor', *DIAGNOSTIC_COLUMNS])
            for factor in (.1, .01, 0.):
                values = {key: round(parameters[key]*factor, 10) for key in light}
                card.write_text(set_card(original, values))
                for row in pole_rows(folder, reference, 4, 1.e-9, f'-{factor}'):
                    out.writerow([factor, *row])
    finally:
        card.write_text(original)
    print('Raw virtual diagnostics saved. The single pole disagrees with the massive prediction.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mg', type=Path)
    p.add_argument('ufo', type=Path)
    p.add_argument('--reuse', action='store_true', help='Reuse the existing physical exports')
    args = p.parse_args()
    if args.reuse:
        os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                          OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    else:
        pair.four.prepare(args.mg.resolve(), args.ufo.resolve())
        export()
    diagnostics(trees())
