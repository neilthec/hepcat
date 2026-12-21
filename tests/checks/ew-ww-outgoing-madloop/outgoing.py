#!/usr/bin/env python3
"""MadLoop projections of the bosonic W-pair production vertices."""
import argparse
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-ww-neutral-madloop'))
import neutral

ww = neutral.ww

# Require one neutral attachment and both external W bosons. Count all
# internal links explicitly to exclude Goldstones, ghosts and fermions.
SECTORS = {
    'photon': (3, [(24, 24, 22)]),
    'weak': (6, [(24, 24, 23), (24, 24, 25)]),
    'mixed': (4, [(24, 23, 23), (24, 25, 25), (24, 23, 25)]),
    'pair': (5, [(24, 24), (23, 23), (25, 25)]),
    'single': (10, [(24, 22), (24, 23), (24, 25)]),
}


def pattern(edges):
    return '*'.join(f'(loop_pdgs.count({x})=={edges.count(x)})'
                    for x in sorted(set(edges)))


def filter_for(name):
    sectors = SECTORS[name][1]
    n = len(sectors[0])
    return (f'(n=={n})*(struct_pdgs.count(22)+struct_pdgs.count(23)+struct_pdgs.count(25)==1)'
            '*(struct_pdgs.count(24)==1)*(struct_pdgs.count(-24)==1)'
            '*('+'+'.join(pattern(edges) for edges in sectors)+')')

def shell_checks(name, folder, writers, native):
    data = {}
    for tag, window, output in [('', None, native), ('shell', '1.e-9', writers),
                                ('wide', '1.e-8', None)]:
        if window and folder:
            neutral.current.link_shell_probe(name, folder, window)
        for beam in ('e', 'x'):
            data[tag, beam] = neutral.check(name, folder, beam, output, tag)
    for beam in ('e', 'x'):
        reference = data['shell', beam]
        for variant in ('', 'wide'):
            errors = [max(abs(row[i]-data[variant, beam][k][i])/reference[k[:2]][0]
                          for k, row in reference.items()) for i in range(6)]
            print(name, beam, variant or 'native', 'vs shell / Born', errors, flush=True)
            if max(*errors[:3], errors[5]) > 1.e-11 or (variant and max(errors) > 1.e-11):
                raise ValueError('Check scalar input treatment')


def run(description, sectors, select, shell, prefix):
    """Share the projection and precision controls with the four-point study."""
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('mg', type=Path)
    parser.add_argument('ufo', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse', action='store_true', help='reuse the generated projects')
    mode.add_argument('--replay', action='store_true', help='read the saved raw MadLoop results')
    args = parser.parse_args()
    if not (args.reuse or args.replay):
        ww.pair.four.prepare(args.mg.resolve(), args.ufo.resolve())
        neutral.current.boxes.prepare()
        for name in sectors:
            ww.pair.generate(name, ['import model WeakBoxes-full',
                f'generate e- e+ > w- w+ [virt=QED] --loop_filter={select(name)}'])
            print(name, 'generated', flush=True)
    elif args.reuse:
        neutral.reuse()
    # The shared compiler checks the number of loops and rejects R2 or UV vertices.
    neutral.SECTORS = sectors
    with Path('averaged.csv').open('w') as avg, Path('helicity.csv').open('w') as hel, \
            Path(prefix+'averaged.csv').open('w') as raw_avg, Path(prefix+'helicity.csv').open('w') as raw_hel:
        writers = neutral.tables(avg, hel)
        native = neutral.tables(raw_avg, raw_hel)
        for name in sectors:
            folder = None if args.replay else neutral.compile_probe(name)
            if name in shell:
                shell_checks(name, folder, writers, native)
            else:
                for beam in ('e', 'x'):
                    neutral.check(name, folder, beam, writers)


if __name__ == '__main__':
    run(__doc__, SECTORS, filter_for, {'photon'}, 'native-photon-')
