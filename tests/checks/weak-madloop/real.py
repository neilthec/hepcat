"""Native MadGraph tree tests of unequal-mass QCD radiation."""
import csv
import os
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
from generate import ALPHAS, HERE, MASSES, MW, generate, masses, prepare, sample

REAL = {'wtbg': ('w+ > t b~ g', 'wp_tbxg', 3, 3),
        'tbwg': ('t > b w+ g', 't_bwpg', 6, 2)}


def setup():
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1')
    if len(sys.argv) > 2:
        raise SystemExit('Usage: python3 real.py [path-to-MG5]')
    if len(sys.argv) == 2:
        prepare(Path(sys.argv[1]).resolve(strict=True), with_loops=False)
        generate({key: value[:3] for key, value in REAL.items()}, 'real')
    elif not Path('real/SubProcesses').is_dir():
        raise ValueError('Supply the MG5 path from an empty working directory')


def build(channel):
    _, suffix, divisor, bottom = REAL[channel]
    folder, = Path('real/SubProcesses').glob('P*_' + suffix)
    source = (folder / 'matrix.f').read_text()
    if not re.search(r'DATA IDEN/\s*' + str(divisor) + '/', source):
        raise ValueError('Unexpected initial spin and color average')
    driver = (HERE / 'real.f').read_text().replace('@BOTTOM@', str(bottom))
    (folder / 'check_sa.f').write_text(driver)
    with Path(channel + '.build').open('w') as out:
        subprocess.run(['make', '-j1', 'check'], cwd=folder, check=True,
                       stdout=out, stderr=subprocess.STDOUT)
    return folder


def main():
    setup()
    card = Path('real/Cards/param_card.dat')
    base = card.read_text()
    with Path('real.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow('channel mt mb mw x y alpha_s born'.split())
        for channel in REAL:
            print('Checking', channel, flush=True)
            folder = build(channel)
            try:
                for mt, mb in MASSES[channel[:-1]]:
                    expected = (MW, mt, mb) if channel == 'wtbg' else (mt, mb, MW)
                    card.write_text(masses(base, mt, mb))
                    for fraction in (.18, .43, .77):
                        for cosine in (.33, -.64, .12):
                            label = f'{channel}-{mt}-{mb}-{fraction}-{cosine}'
                            raw = sample(folder, label, (fraction, cosine))
                            x, y, alpha, born = raw[3:]
                            if (any(abs(a-b) > 1.e-10 for a, b in zip(raw, expected))
                                    or abs(alpha-ALPHAS) > 1.e-14 or born <= 0 or x <= 0
                                    or (y if channel == 'wtbg' else -y) <= 0):
                                raise ValueError('Invalid real emission result in ' + label)
                            writer.writerow([channel, mt, mb, MW, x, y, alpha, born])
            finally:
                card.write_text(base)


if __name__ == '__main__':
    main()
