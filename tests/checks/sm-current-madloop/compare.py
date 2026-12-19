"""Generate and compare massless quark decay currents with native MadLoop."""
import argparse
import csv
from math import isfinite, pi
import os
from pathlib import Path
import re
import shutil
import subprocess


HERE = Path(__file__).resolve().parent
MODELS = HERE.parents[2]/'models'
MZ, MW = 91.188, 80.41900244575616
ALPHA, ALPHAS = 1/132.507, .118
CF = 4/3
# Grouping by generation prevents the exporter merging identical flavors.
GROUPS = {
    'first': {'zup': ('z > u u~', 'z_uux'), 'wud': ('w+ > u d~', 'wp_udx'),
              'zdown': ('z > d d~', 'z_ddx')},
    'second': {'zcharm': ('z > c c~', 'z_ccx'), 'wcs': ('w+ > c s~', 'wp_csx'),
               'zstrange': ('z > s s~', 'z_ssx')},
}


def prepare(mg, *, with_loops=True):
    if any(Path.cwd().iterdir()) or Path.cwd().is_relative_to(mg):
        raise ValueError('Generate in an empty directory outside MadGraph')
    if 'version = 3.8.1\n' not in (mg/'VERSION').read_text():
        raise ValueError('Fortran interface tested with MG5_aMC 3.8.1')
    Path('home').mkdir()
    shutil.copytree(mg, 'MG', symlinks=True, ignore=shutil.ignore_patterns(
        '*.pyc', '__pycache__', 'installation-check'))
    config = Path('MG/input/mg5_configuration.txt')
    if not config.resolve().is_relative_to(Path('MG').resolve()):
        raise ValueError('Use an installation with a local configuration file')
    with config.open('a') as out:
        out.write('\nauto_update = 0\nautomatic_html_opening = False\nnb_core = 1\n')
    if not with_loops:
        return
    # No IREGI calls in these tests. Speed up the unused library build.
    make = Path('MG/vendor/IREGI/src/makefile_ML5_lib')
    if make.is_file() and make.resolve().is_relative_to(Path('MG').resolve()):
        make.write_text(make.read_text().replace('\nFFLAGS=-O -g ', '\nFFLAGS=-O0 '))


def generate(group):
    commands = ['set automatic_html_opening False', 'set auto_update 0',
                'set nb_core 1', 'set output_dependencies external',
                'set ninja None', 'set collier None', 'set gauge Feynman',
                'import model loop_sm-no_widths']
    for i, (process, _) in enumerate(GROUPS[group].values()):
        commands.append(('add process ' if i else 'generate ')+process+' [virt=QCD]')
    commands.extend(['output standalone '+group+' -f','quit'])
    script = Path(group+'.mg5')
    script.write_text('\n'.join(commands)+'\n')
    log = Path(group+'.log')
    with log.open('w') as out:
        subprocess.run(['MG/bin/mg5_aMC', script.name], check=True,
                       stdout=out, stderr=subprocess.STDOUT)
    if log.read_text().count('1 Born, 1 loops, 1 R2, 0 UV') != len(GROUPS[group]):
        raise ValueError('Unexpected diagram content. See '+log.name)
    card = Path(group)/'Cards/MadLoopParams.dat'
    settings = re.sub(r'(?m)^(#\w+\n)!', r'\1', card.read_text())
    for key, value in [('MLReductionLib','1'), ('HelicityFilterLevel','0'),
                       ('UseLoopFilter','.FALSE.'), ('CTModeInit','1'),
                       ('CTModeRun','4'), ('WriteOutFilters','.FALSE.')]:
        settings, n = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+value, settings)
        if n != 1:
            raise ValueError('Missing MadLoop parameter '+key)
    card.write_text(settings)


def build(folder, mode):
    source = (folder/'loop_matrix.f').read_text()
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES', source)[1]
    if not re.search(r'DATA IDEN/\s*3/', source):
        raise ValueError('Unexpected vector spin average')
    (folder/'check_sa.f').write_text((HERE/'scan.f').read_text().replace('@PREFIX@', prefix))
    with Path(mode+'.build').open('w') as out:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=out, stderr=subprocess.STDOUT)


def compare(folder, mode, ratio, engine, report):
    run = subprocess.run(['./check'], cwd=folder, input=str(ratio)+'\n', text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f'{mode}-{ratio}.raw').write_text(run.stdout)
    run.check_returncode()
    line, = (x for x in run.stdout.splitlines() if x.startswith('RESULT'))
    mass, mu, alpha_s, born, finite, single, double, status = map(float, line.split()[1:])
    target = MZ if mode.startswith('z') else MW
    if (status != 120 or born <= 0 or abs(mass-target) > 1e-11
            or abs(mu-ratio*target) > 1e-11 or abs(alpha_s-ALPHAS) > 1e-14):
        raise ValueError(f'MadLoop input mismatch or failure in {mode}, {line}')
    norm = born*alpha_s*CF/(2*pi)
    reference = [v/norm for v in (double,single,finite)]
    command = [engine, MODELS, mode, *map(str,(MZ,MW,ALPHA,ALPHAS)), '--terms', str(mu)]
    values = list(map(float, subprocess.check_output(command, text=True).split()))
    if len(values) != 10 or not all(map(isfinite, [mass,mu,alpha_s,born,*reference,*values])):
        raise ValueError(f'Invalid output for {mode}')
    # The integrated dipole and real remainder are not in MadLoop's virtual output.
    tree = values[2]
    terms = values[3:6]
    errors = [abs(tree-born)/born, *(abs(a-b) for a,b in zip(terms, reference))]
    report.writerow([mode, mass, mu, alpha_s, born, double, single, finite, *reference,
                     tree, *terms, *errors])
    if max(errors) > 1e-10:
        raise ValueError(f'{mode} mu/M={ratio} mismatch. Errors {errors}')
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mg5', type=Path, help='Generate in an empty working directory')
    parser.add_argument('--engine', type=Path, required=True, help='hepcat-sm-current executable')
    args = parser.parse_args()
    engine = args.engine.resolve(strict=True)
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1')
    if args.mg5:
        prepare(args.mg5.resolve(strict=True))
    elif not all(Path(group,'SubProcesses').is_dir() for group in GROUPS):
        parser.error('Run in a generated directory or supply --mg5 in an empty one')
    with Path('comparison.csv').open('w',newline='') as out:
        table = csv.writer(out)
        table.writerow('channel mass mu alpha_s mad_born raw_double raw_single raw_finite '
                       'mad_double mad_single mad_finite hepcat_born hepcat_double hepcat_single '
                       'hepcat_finite born_relative double_abs single_abs finite_abs'.split())
        for group, channels in GROUPS.items():
            if args.mg5:
                print('Generating', group, 'generation decays', flush=True)
                generate(group)
            for mode, (_, suffix) in channels.items():
                folder, = Path(group,'SubProcesses').glob('P*_'+suffix)
                if args.mg5:
                    build(folder,mode)
                rows = [compare(folder,mode,r,engine,table) for r in (1.,.5,2.)]
                errors = [max(v) for v in zip(*rows)]
                print(f'{mode:9} 3 scales   Born relative {errors[0]:.4g}   '
                      f'largest absolute coefficient error {max(errors[1:]):.4g}', flush=True)


if __name__ == '__main__':
    main()
