#!/usr/bin/env python3
"""Generate independent neutral-current MadLoop tables and compare the HEPCAT result."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from inclusive import ROOT

CHECKS = ROOT / 'tests/checks'
CHANNELS = {
    'ew-lepton': ('charged-pair-full', 'currents', [], ['--compare', CHECKS / 'charged-pair-full-reference']),
    'ew-neutrino': ('neutral-pair', 'portal', [], ['--madloop']),
    'qcd-lepton': ('pair-gluon', 'pairs', [], ['--madloop']),
    'qcd-neutrino': ('pair-gluon', 'pairs', ['--neutrinos'], ['--madloop-neutrino']),
}


def run(name, args):
    target, program, flags, comparison = CHANNELS[name]
    exe = args.build / ('test_sm_' + target.replace('-', '_'))
    if args.reference:
        ref = args.reference / name
        if not ref.is_dir():
            raise FileNotFoundError(ref)
        subprocess.run([exe, ROOT / 'models', *comparison, ref], check=True)
        return
    ref = args.records / name
    ref.mkdir(parents=True, exist_ok=False)
    probe = CHECKS / (target + '-madloop') / (program + '.py')
    work = Path(tempfile.mkdtemp(dir=args.scratch, prefix='hepcat-' + name + '-')).resolve()
    print(name, 'generating in', work, flush=True)
    # Leave a failed generation in place to diagnose or replay the failed point.
    subprocess.run([sys.executable, '-Bu', probe, args.madgraph.resolve(), args.ufo.resolve(),
                    *flags], cwd=work, check=True)
    for table in work.glob('*.csv'):
        shutil.copy2(table, ref / table.name)
    with (ref / 'check.txt').open('w') as log:
        subprocess.run([exe, ROOT / 'models', *comparison, ref], check=True, stdout=log)
    print((ref / 'check.txt').read_text().strip(), flush=True)
    shutil.rmtree(work)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--build', type=Path, required=True)
    p.add_argument('--channel', action='append', choices=CHANNELS)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument('--reference', type=Path, help='Replay existing subdirectories without generation')
    group.add_argument('--records', type=Path, help='Save the newly generated tables in this directory')
    p.add_argument('--madgraph', type=Path)
    p.add_argument('--ufo', type=Path)
    p.add_argument('--scratch', type=Path, default=ROOT / 'tests/results')
    args = p.parse_args()
    if args.records and (not args.madgraph or not args.ufo):
        p.error('--records requires both --madgraph and --ufo')
    for name in args.channel or CHANNELS:
        run(name, args)


if __name__ == '__main__':
    main()
