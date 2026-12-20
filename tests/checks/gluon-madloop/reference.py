"""Native MadLoop helicity-resolved squared virtual four-gluon test."""
import csv
from math import isfinite
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent / 'sm-current-madloop'))
from compare import prepare


def generate(mg):
    prepare(Path(mg).resolve(strict=True))
    model = Path('MG/models/loop_sm')
    card = (model / 'restrict_no_widths.dat').read_text()
    for label in ('MB', 'MT', 'ymb', 'ymt'):
        card, count = re.subn(r'(?m)^( +[56] +)\S+( +# ' + label + r' *)$',
                              lambda m: m[1] + '0.000000e+00' + m[2], card)
        if count != 1:
            raise ValueError('Missing input ' + label)
    (model / 'restrict_6fzero.dat').write_text(card)
    commands = ['set automatic_html_opening False', 'set auto_update 0',
                'set nb_core 1', 'set output_dependencies external',
                'set ninja None', 'set collier None', 'set gauge Feynman',
                'import model loop_sm-6fzero',
                'generate g g > g g QED=0 [sqrvirt=QCD]',
                'output standalone gluons -f', 'quit']
    Path('gluons.mg5').write_text('\n'.join(commands) + '\n')
    with Path('gluons.log').open('w') as out:
        subprocess.run(['MG/bin/mg5_aMC', 'gluons.mg5'], check=True,
                       stdout=out, stderr=subprocess.STDOUT)
    if not Path('gluons/Cards/param_card.dat').is_file():
        raise RuntimeError('Standalone export failed, see gluons.log')


def setup():
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1')
    if len(sys.argv) > 2:
        raise SystemExit('Usage: python3 reference.py [path-to-MG5]')
    if len(sys.argv) == 2:
        generate(sys.argv[1])
    elif not Path('gluons/SubProcesses').is_dir():
        raise ValueError('Supply the MG5 path from an empty working directory')


def build():
    folder, = Path('gluons/SubProcesses').glob('P*_gg_gg')
    source = (folder / 'loop_matrix.f').read_text()
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIXHEL_THRES', source)[1]
    driver = (HERE / 'square.f').read_text().replace('@PREFIX@', prefix)
    (folder / 'check_sa.f').write_text(driver)
    with Path('gluons.build').open('w') as out:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=out, stderr=subprocess.STDOUT)
    return folder


def configure(mode):
    card = Path('gluons/Cards/MadLoopParams.dat')
    text = re.sub(r'(?m)^(#\w+\n)!', r'\1', card.read_text())
    for key, value in [('MLReductionLib', '1'), ('HelicityFilterLevel', '0'),
                       ('UseLoopFilter', '.FALSE.'), ('CTModeInit', '1'),
                       ('CTModeRun', str(mode)), ('WriteOutFilters', '.FALSE.')]:
        text, count = re.subn(r'(?m)^#' + key + '\n.*$', '#' + key + '\n' + value, text)
        if count != 1:
            raise RuntimeError('Missing MadLoop parameter ' + key)
    card.write_text(text)


def sample(folder, energy, cosine, alpha, hel, mode):
    data = (energy, cosine, alpha, hel)
    run = subprocess.run(['./check'], cwd=folder, input=' '.join(map(str, data)) + '\n',
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f'gg-{mode}-{cosine}-{alpha}-{hel}.raw').write_text(run.stdout)
    run.check_returncode()
    line, = (x for x in run.stdout.splitlines() if x.startswith('RESULT'))
    values = list(map(float, line.split()[1:]))
    if not all(map(isfinite, values)):
        raise ValueError('Nonfinite result, ' + line)
    return values


def helicities(folder):
    """Read physical helicity IDs and check the color and spin divisors."""
    source = (folder / 'loop_matrix.f').read_text()
    for name, value in [('IDEN', 512), ('HELAVGFACTOR', 4)]:
        if not re.search(r'DATA ' + name + r'/\s*' + str(value) + '/', source):
            raise ValueError('Unexpected divisor ' + name)
    card = Path('gluons/Cards/param_card.dat').read_text().split('Block mass')[1].split('Block')[0]
    for pdg in range(1, 7):
        entry = re.search(r'(?m)^\s+' + str(pdg) + r'\s+(\S+)', card)
        if entry is None or float(entry[1]) != 0.:
            raise ValueError('Expected six massless quarks')
    table, = (folder.parent / 'MadLoop5_resources').glob('*HelConfigs.dat')
    states = [tuple(map(int, line.split())) for line in table.read_text().splitlines()]
    ids = [states.index(s)+1 for s in [(-1, -1, 1, 1), (1, 1, -1, -1)]]
    if ids != [4, 13]:
        raise ValueError('Unexpected helicity order')
    return ids


def evaluate(folder, hels, mode):
    configure(mode)
    values = {}
    energy = 500.
    for cosine in (-.6, .2, .75):
        for alpha in (.09, .118, .14):
            for hel in hels:
                mu, a, finite, single, double, code = sample(folder, energy, cosine, alpha, hel, mode)
                if (code != {1: 110, 4: 120, 5: 120}[mode] or finite <= 0
                        or abs(a-alpha) > 1.e-14 or abs(mu-energy) > 1.e-10):
                    raise ValueError('MadLoop input or precision mismatch')
                values[(6, energy, cosine, mu, alpha, hel)] = [finite, 128*finite, single, double]
    return values


def main():
    setup()
    folder = build()
    hels = helicities(folder)
    dp = evaluate(folder, hels, 1)
    reverse = evaluate(folder, hels, 5)
    qp = evaluate(folder, hels, 4)
    deviation = max(abs(dp[k][0]/qp[k][0]-1) for k in qp)
    print('Maximum relative DP to QP difference', deviation)
    # Both independent orderings of the high-precision reduction must agree.
    reversed_error = max(abs(reverse[k][0]/qp[k][0]-1) for k in qp)
    print('Maximum relative QP order reversal difference', reversed_error)
    residue = max(max(abs(s), abs(d))/finite for finite, _, s, d in qp.values())
    print('Maximum relative pole slot', residue)
    if reversed_error > 1.e-10 or residue > 1.e-10:
        raise ValueError('Inconsistent quadruple precision reductions')
    with Path('gluon.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow('nf energy cosine mu alpha_s hel raw_square color_sum single_slot double_slot'.split())
        for key, values in qp.items():
            writer.writerow([*key, *values])


if __name__ == '__main__':
    main()
