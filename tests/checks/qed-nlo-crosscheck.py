#!/usr/bin/env python3
"""Run the two HEPCAT integrations and an independent MG5_aMC NLO calculation.

The argument is a physical QED crossing with two beams and 3 to 5 final
particles. Each step stores its own logs. A new output directory avoids
mixing samples. Run the individual drivers to vary statistics or cuts.
"""
import argparse
from pathlib import Path
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
HOSTS = HERE.parents[1] / 'csource/qed_nlo'
sys.path.insert(0, str(HOSTS))
from channels import FIVE, SIX, SEVEN, code


def preflight(a, parser):
    for name in ('madgraph', 'calchep', 'library', 'output', 'collier', 'ninja'):
        path = getattr(a, name)
        if path is not None:
            path = path.resolve()
            if any(c.isspace() for c in str(path)):
                parser.error(f'Choose a path without spaces for --{name}')
            setattr(a, name, path)
    if a.output.is_relative_to(a.madgraph):
        parser.error('Keep the work directory outside the MadGraph installation')
    if a.output.exists():
        parser.error('Select a new output directory')
    files = [a.library, a.calchep/'lib/n_calchep.o', a.madgraph/'bin/mg5_aMC']
    if a.collier:
        files.append(a.collier/'libcollier.a')
        if not (a.collier/'modules').is_dir():
            parser.error('Missing COLLIER modules directory')
    if a.ninja:
        files.extend([a.ninja/'libninja.a', a.ninja/'libavh_olo.a',
                      a.ninja.parent/'include/mninja.mod'])
    for path in files:
        if not path.is_file():
            parser.error(f'Missing input {path}')
    if a.sample and (any(min(job)<1 for job in a.sample) or
                     len(set(job[0] for job in a.sample)) != len(a.sample)):
        parser.error('Native samples need positive budgets and distinct seeds')
    if not 0 < a.percent < 100:
        parser.error('The target percentage must lie between 0 and 100')
    if not 1 <= a.seed <= 800000000:
        parser.error('Use a positive seed no greater than 800000000')



def commands(a):
    legs = a.process
    dest = a.output
    for host, root, seed in [('calchep', a.calchep, a.seed), ('madevent', a.madgraph, a.seed+2994)]:
        # Higher-point virtual calls are expensive. Keep the tree and
        # subtraction budgets separate even in the first comparison.
        options = []
        if host == 'madevent' and len(legs) == 7 and not legs[2:].strip('a'):
            options.append('--massless-phase-space')
        yield [HOSTS/host/'run.py', '--calchep' if host == 'calchep' else '--madgraph',
               root, '--library', a.library, '--output', dest/host, '--process', legs,
               '--terms', '4', '5', '2', '--seed', str(seed), *options]
    native = []
    if a.collier:
        native.extend(['--collier', a.collier])
    if a.ninja:
        native.extend(['--ninja', a.ninja])
    if len(legs) == 7:
        native.extend(['--all-loop-helicities', '--strict-poles', '--mixed-precision-rescue'])
        if a.collier and a.ninja:
            native.append('--collier-first')
    if a.sample:
        for sample in a.sample:
            native.extend(['--sample', *map(str, sample)])
    elif a.seed != 3127:
        # Shift all native streams by the same offset without changing
        # the number of independent grids or any integration budget.
        import runpy
        sys.path.insert(0, str(HERE/'qed-nlo-native'))
        try:
            budgets = runpy.run_path(str(HERE/'qed-nlo-native/run.py'))['PRODUCTION']
        finally:
            sys.path.pop(0)
        for seed, *grid in budgets[len(legs)]:
            native.extend(['--sample', str(seed+a.seed-3127), *map(str, grid)])
    yield [HERE/'qed-nlo-native/run.py', a.madgraph, '--work', dest/'native',
           '--channels', legs, '--single-grid', *native]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('process', choices=[l for l in FIVE+SIX+SEVEN if l.strip('a')])
    for name in ('madgraph','calchep','library','output'):
        p.add_argument('--'+name, type=Path, required=True)
    p.add_argument('--collier', type=Path, help='Optional static double-precision COLLIER for MadLoop')
    p.add_argument('--ninja', type=Path, help='MadLoop Ninja lib directory for precision rescue')
    p.add_argument('--seed', type=int, default=3127, help='Base seed for all three integrations')
    p.add_argument('--sample', nargs=5, type=int, action='append',
                   metavar=('SEED','GRID','GRID_ITERS','POINTS','ITERS'),
                   help='Override native MadFKS budgets and seeds. Repeat for multiple grids.')
    p.add_argument('--percent', type=float, help='Target for CPU projection, in percent')
    a = p.parse_args()
    if a.percent is None:
        a.percent = .3 if len(a.process)==5 else 1.
    preflight(a, p)
    if os.environ.get('HEPCAT_NLO_MG') or os.environ.get('HEPCAT_NLO_MG_RESCUE'):
        p.error('Unset HEPCAT_NLO_MG and HEPCAT_NLO_MG_RESCUE. The HEPCAT jobs must use their own matrix elements.')
    a.output.mkdir(parents=True, exist_ok=False)

    def run(cmd, **kwargs):
        subprocess.run([sys.executable, '-B', *cmd], check=True, **kwargs)

    for cmd in commands(a):
        print('Running', cmd[0], a.process, flush=True)
        run(cmd)
    runs = sorted((a.output/'native'/('NLO_'+code(a.process))/'Events').glob('run_*'))
    if not runs:
        raise RuntimeError('No native fixed-order result')
    with (a.output/'madfks.tsv').open('w') as out:
        run([HERE/'qed-nlo-native/analysis.py', *runs], stdout=out)
    report = a.output/'comparison.tsv'
    with report.open('w') as out:
        run([HERE/'qed-nlo-higher.py', '--process', a.process, '--percent', str(a.percent),
             '--calchep', a.output/'calchep/terms.tsv',
             '--madevent', a.output/'madevent/terms.tsv',
             '--madgraph', a.output/'madfks.tsv'], stdout=out)
    print(report.read_text(), end='')


if __name__ == '__main__':
    main()
