"""Independent charged-current virtual QCD checks with native MadLoop."""
import csv
from math import isfinite, pi
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent / 'open-madloop'))
from reference import COLUMNS, RATIOS, generate, prepare, row, sample

MW, ALPHAS = 80.41900244575616, .118
CHANNELS = {'wtb': ('w+ > t b~', 'wp_tbx', 3), 'tbw': ('t > b w+', 't_bwp', 6)}
MASSES = {'wtb': [(35., 4.7), (55., 10.), (65., 5.)],
          'tbw': [(173., 4.7), (140., 10.), (190., 5.)]}


def setup():
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1')
    if len(sys.argv) > 2:
        raise SystemExit('Usage: python3 reference.py [path-to-MG5]')
    if len(sys.argv) == 2:
        prepare(Path(sys.argv[1]).resolve(strict=True))
        generate(CHANNELS, 'weak')
    elif not Path('weak/SubProcesses').is_dir():
        raise ValueError('Supply the MG5 path from an empty working directory')


def build(channel):
    _, suffix, divisor = CHANNELS[channel]
    folder, = Path('weak/SubProcesses').glob('P*_' + suffix)
    source = (folder / 'loop_matrix.f').read_text()
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES', source)[1]
    if not re.search(r'DATA IDEN/\s*' + str(divisor) + '/', source):
        raise ValueError('Unexpected initial spin and color average')
    driver = (HERE / 'decay.f').read_text().replace('@PREFIX@', prefix)
    (folder / 'check_sa.f').write_text(driver)
    with Path(channel + '.build').open('w') as out:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=out, stderr=subprocess.STDOUT)
    return folder


def masses(card, mt, mb):
    for label, value in [('MT', mt), ('ymt', mt), ('MB', mb), ('ymb', mb)]:
        card, n = re.subn(r'(?m)^( +[56] +)\S+( +# ' + label + r' *)$',
                          lambda x: x[1] + f'{value:.10e}' + x[2], card)
        if n != 1:
            raise ValueError('Missing parameter ' + label)
    return card


def evaluate(folder, label, expected, ratio, cosine):
    raw = sample(folder, f'{label}-{ratio}-{cosine}', (ratio, cosine))
    if (len(raw) != 10 or raw[-1] != 110
            or any(abs(x-y) > 1.e-10 for x, y in zip(raw, expected))
            or abs(raw[3]-expected[0]*ratio) > 1.e-10 or abs(raw[4]-ALPHAS) > 1.e-14):
        raise ValueError(f'Mass, scale or precision mismatch in {label}: {raw}')
    return raw[3:-1]


def main():
    setup()
    loop = Path('weak/Cards/MadLoopParams.dat')
    settings, n = re.subn(r'(?m)^#CTModeRun\n.*$', '#CTModeRun\n1', loop.read_text())
    if n != 1:
        raise ValueError('Missing CutTools precision setting')
    loop.write_text(settings)
    card = Path('weak/Cards/param_card.dat')
    base = card.read_text()
    worst = 0.
    with Path('virtual.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(('channel mt mb mw ' + COLUMNS).split())
        for channel in CHANNELS:
            print('Checking', channel, flush=True)
            folder = build(channel)
            try:
                for mt, mb in MASSES[channel]:
                    expected = (MW, mt, mb) if channel == 'wtb' else (mt, mb, MW)
                    card.write_text(masses(base, mt, mb))
                    for ratio in RATIOS:
                        label = f'{channel}-{mt}-{mb}'
                        raw = evaluate(folder, label, expected, ratio, .6)
                        rotated = evaluate(folder, label, expected, ratio, -.3)
                        worst = max(worst, *(abs(a-b)/max(1., abs(a)) for a, b in zip(raw, rotated)))
                        row(writer, [channel, mt, mb, MW], raw, ratio*expected[0], 4./3)
            finally:
                card.write_text(base)
    print('Largest rotation difference', worst)
    if not isfinite(worst) or worst > 1.e-8:
        raise ValueError('Failed rotation check')


if __name__ == '__main__':
    main()
