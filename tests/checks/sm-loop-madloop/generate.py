"""Generate independent loop-induced amplitudes using MadGraph's EW UFO."""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
# V V -> h uses all nine charged flavors. The remaining rows test scattering.
FERMIONS = (173, 4.2, 1.3, .095, .00216, .0047, .0005, .105, 1.777)
BOX = (173, 4.7, 3.5, 2.5, 1.5, 1.)
LIGHT = (173, 4.7, 0., 0., 0., 0.)
# Key, process, masses in (t,b,c,s,u,d,e,mu,tau) order, IDEN, loop counts.
CASES = {
    'gg': ('g g > h [noborn=QCD]', FERMIONS, 256, (12, 6, 0)),
    'aa': ('a a > h [noborn=QED]', FERMIONS, 4, (44, 10, 0)),
    'za': ('z a > h [noborn=QED]', FERMIONS, 6, (44, 10, 2)),
    'ggaa': ('g g > a a [noborn=QCD]', BOX, 512, (36, 6, 0)),
    'ggaa0': ('g g > a a [noborn=QCD]', LIGHT, 512, ('24(+12)', 6, 0)),
    'ggza': ('g g > z a [noborn=QCD]', BOX, 256, (36, 6, 0)),
    'ggzz': ('g g > z z [noborn=QCD]', BOX, 512, (48, 12, 0)),
    'ggww': ('g g > w+ w- [noborn=QCD]', BOX, 256, (42, 15, 0)),
    'gghh': ('g g > h h [noborn=QCD]', BOX, 512, (48, 12, 0)),
    'ggzzbare': ('g g > z z / h [noborn=QCD]', BOX, 512, (36, 6, 0)),
}


def prepare(mg, ufo):
    if any(Path.cwd().iterdir()) or Path.cwd().is_relative_to(mg):
        raise ValueError('Start in an empty directory outside MadGraph')
    if 'version = 3.8.1\n' not in (mg/'VERSION').read_text():
        raise ValueError('The Fortran hooks are for MG5_aMC 3.8.1')
    Path('home').mkdir()
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1')
    ignore = shutil.ignore_patterns('*.pkl', '*.pyc', '__pycache__', 'installation-check')
    shutil.copytree(mg, 'MG', symlinks=True, ignore=shutil.ignore_patterns(
        'loop_qcd_qed_sm', '*.pyc', '__pycache__', 'installation-check'))
    # Only parameter restrictions change. Couplings, counterterms, and matrix
    # elements are those of the original distribution.
    shutil.copytree(ufo, 'MG/models/loop_qcd_qed_sm', ignore=ignore)
    if Path('MG/input/mg5_configuration.txt').is_symlink():
        raise ValueError('Use a MadGraph installation with a local configuration')
    with Path('MG/input/mg5_configuration.txt').open('a') as config:
        config.write('\nauto_update = 0\nautomatic_html_opening = False\nnb_core = 1\n')
    # As in the QED tests, expedite compilation of unused IREGI. CutTools
    # supplies all matrix elements.
    make = Path('MG/vendor/IREGI/src/makefile_ML5_lib')
    if make.is_file() and not make.is_symlink():
        make.write_text(make.read_text().replace('\nFFLAGS=-O -g ', '\nFFLAGS=-O0 '))


def card_value(text, key, number):
    pattern = r'(?m)^( +\d+ +)\S+( +# '+key+r' *)$'
    result, count = re.subn(pattern, lambda m: m[1]+format(number, '.8e')+m[2], text)
    if count != 1:
        raise ValueError('Expected one card parameter '+key)
    return result


def generate(name):
    process, masses, denominator, counts = CASES[name]
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model/'restrict_with_b_mass_no_widths.dat').read_text()
    keys = zip('MT MB MC MS MU MD Me MM MTA'.split(), 'ymt ymb ymc yms ymup ymdo yme ymm ymtau'.split())
    for names, mass in zip(keys, masses):
        for key in names:
            # MG fixes exact unit parameters during restriction. Restore
            # the target value in the exported run's own card.
            card = card_value(card, key, 1.1 if mass == 1 else mass)
    card = card_value(card, 'aEWM1', 132.507)
    card = card_value(card, 'MH', 125.)
    (model/f'restrict_{name}.dat').write_text(card)
    commands = Path(name+'.mg5')
    commands.write_text(f'''set automatic_html_opening False
set auto_update 0
set nb_core 1
set output_dependencies external
set ninja None
set collier None
set gauge Feynman
import model loop_qcd_qed_sm-{name}
generate {process}
output madevent {name} -f
quit
''')
    log = Path(name+'.log')
    with log.open('w') as output:
        subprocess.run(['MG/bin/mg5_aMC', commands.name], stdout=output,
                       stderr=subprocess.STDOUT, check=True)
    loops, rational, uv = counts
    if f'0 Born, {loops} loops, {rational} R2, {uv} UV' not in log.read_text():
        raise ValueError(f'Unexpected loop content, see {log}')
    folder = Path(name)
    p, = folder.glob('SubProcesses/PV*')
    # The driver directly reads JAMPL. Fail if the generated layout changes.
    flow = (p/'compute_color_flows.f').read_text()
    matrix = (p/'loop_matrix.f').read_text()
    if not (all(key in flow for key in ('NLOOPFLOWS=1)', 'NLOOPAMPSO=1)',
                                          'COMMON/ML5_0_0_1_JAMPL/JAMPL'))
            and re.search(r'DATA IDEN/\s*(\d+)/', matrix)[1] == str(denominator)):
        raise ValueError('Unexpected MadLoop color or averaging convention')
    if masses == BOX:
        param = folder/'Cards/param_card.dat'
        param.write_text(card_value(card_value(param.read_text(), 'MD', 1.), 'ymdo', 1.))
    params = folder/'Cards/MadLoopParams.dat'
    # Activate defaults that are commented out for the interactive shell.
    text = re.sub(r'(?m)^(#\w+\n)!', r'\1', params.read_text())
    for key, value in [('MLReductionLib','1'), ('HelicityFilterLevel','0'),
                       ('UseLoopFilter','.FALSE.'), ('CTModeInit','1'),
                       ('ImprovePSPoint','2' if masses == FERMIONS else '1'),
                       ('CTModeRun','4'), ('WriteOutFilters','.FALSE.')]:
        text, count = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+value, text)
        if count != 1:
            raise ValueError('Missing MadLoop parameter '+key)
    params.write_text(text)
    shutil.copyfile(HERE/'scan.f', p/'check_sa.f')
    shutil.copyfile('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod',
                    p/'avh_olo_forcuttools.mod')
    with Path(name+'.build').open('w') as output:
        for cwd, targets in [(folder/'Source', ['libmodel','libdhelas']), (p, ['check'])]:
            subprocess.run(['make', '-j1', *targets], cwd=cwd, stdout=output,
                           stderr=subprocess.STDOUT, check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('madgraph', type=Path)
    parser.add_argument('ufo', type=Path)
    parser.add_argument('--cases', choices=CASES, nargs='+', default=[c for c in CASES if c!='ggzzbare'])
    args = parser.parse_args()
    prepare(args.madgraph.resolve(), args.ufo.resolve())
    for channel in args.cases:
        print('Generating', channel, CASES[channel][0], flush=True)
        generate(channel)
