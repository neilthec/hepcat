#!/usr/bin/env python3
"""Export on-shell EW counterterms from MadLoop's own compiled model library."""
import argparse
import csv
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

# Share the private MG5 installation setup with the loop-induced tests.
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'sm-loop-madloop'))
from generate import prepare, card_value

CHANNELS = ('HIGGSTADPOLE', 'HMASS2', 'WMASS2', 'ZMASS2', 'HWCFT', 'WWCFT',
            'ZZWCFT', 'AAWCFT', 'AZWCFT', 'ZAWCFT', 'ECOUP', 'SWCOUP')


def generate_model(madgraph, ufo):
    prepare(madgraph, ufo)
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model / 'restrict_with_b_mass_no_widths.dat').read_text()
    # Use distinct nonzero, nonunit switches so both survive UFO restriction.
    for key, value in [('MB', 0), ('ymb', 0), ('epsUV', 1.123), ('epsIR', 1.234),
                       ('MW', 80.419), ('MH', 125), ('MZ', 91.188), ('MT', 173),
                       ('ymt', 173), ('aEWM1', 132.507), ('MU_R', 91.188)]:
        card = card_value(card, key, value)
    (model / 'restrict_ewct.dat').write_text(card)
    commands = Path('ct.mg5')
    commands.write_text('''set automatic_html_opening False
set auto_update 0
set nb_core 1
set output_dependencies external
set ninja None
set collier None
set gauge Feynman
import model loop_qcd_qed_sm-ewct
generate h h > w+ w- [virt=QED]
add process a a > w+ w- [virt=QED]
add process w+ w- > z h [virt=QED]
output standalone ct -f
quit
''')
    with Path('ct.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', commands.name], check=True,
                       stdout=log, stderr=subprocess.STDOUT)


def build_probe():
    log = Path('ct.log').read_text()
    for counts in ('6 Born, 754(+9) loops, 42 R2, 40 UV',
                   '5 Born, 553(+46) loops, 63 R2, 34 UV',
                   '5 Born, 763(+36) loops, 78 R2, 46 UV'):
        if counts not in log:
            raise ValueError('Unexpected MadLoop content. Inspect ct.log')
    # Read the same common block used by the UV vertices. Never parse or
    # translate UFO formulas, or link the HEPCAT library into this executable.
    program = """      program ewprobe
      implicit none
      include 'input.inc'
      call setpara('./param_card.dat')
"""
    for key in CHANNELS:
        program += f"""      write(*,'(A,4ES30.17E3)') 'CT {key} ',
     & MDL_{key}_UV_EW_1EPS_,
     & MDL_{key}_UV_EW_FIN_
"""
    Path('probe.f').write_text(program + '      end\n')
    subprocess.run(['gfortran', '-ffixed-line-length-132', '-Ict/Source/MODEL',
                    'probe.f', 'ct/lib/libmodel.a', '-o', 'probe'], check=True)


def evaluate(parameters, eps_ir):
    cards = Path('ct/Cards')
    text = (cards / 'param_card.dat').read_text()
    for key, value in dict(parameters, epsIR=eps_ir, epsUV=1).items():
        pattern = r'(?m)^( +\d+ +)\S+( +# ' + key + r' *)$'
        text, count = re.subn(pattern, lambda m: m[1] + format(value, '.16g') + m[2], text)
        if count != 1:
            raise ValueError('Expected one parameter ' + key)
    with TemporaryDirectory(dir='.') as directory:
        shutil.copyfile(cards / 'ident_card.dat', Path(directory) / 'ident_card.dat')
        (Path(directory) / 'param_card.dat').write_text(text)
        output = subprocess.check_output([str(Path('probe').resolve())],
                                         cwd=directory, text=True)
    result = {}
    for line in output.splitlines():
        if line.startswith('CT '):
            _, key, *numbers = line.split()
            pole, im_pole, finite, im_finite = map(float, numbers)
            if im_pole != 0 or im_finite != 0 or not all(map(math.isfinite, (pole, finite))):
                raise ValueError('Expected real zero-width counterterms, got ' + line)
            result[key] = (pole, finite)
    if tuple(result) != CHANNELS:
        raise ValueError('Incomplete MadLoop output\n' + output)
    return result


def report(path, parameters):
    uv = evaluate(parameters, 0)
    full = evaluate(parameters, 1)
    rows = []
    for key, (pole, finite) in uv.items():
        if finite != full[key][1]:
            raise ValueError('Finite term changed with IR switch in ' + key)
        rows.append((key, pole, full[key][0] - pole, finite))
    with path.open('w', newline='') as output:
        writer = csv.writer(output, lineterminator='\n')
        writer.writerow(('channel', 'uv', 'ir', 'finite'))
        writer.writerows(rows)
    print('Wrote', path, parameters)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('madgraph', type=Path)
    parser.add_argument('ufo', type=Path)
    parser.add_argument('--reuse', action='store_true', help='Reuse an existing ct build')
    parser.add_argument('--mw', type=float, default=80.419)
    parser.add_argument('--mz', type=float, default=91.188)
    parser.add_argument('--mu', type=float, default=91.188)
    parser.add_argument('--mt', type=float, default=173.)
    parser.add_argument('--alpha-inv', type=float, default=132.507)
    parser.add_argument('--mh', type=float, nargs='+', default=[125., 140.])
    args = parser.parse_args()
    if not args.reuse:
        generate_model(args.madgraph.resolve(), args.ufo.resolve())
    build_probe()
    for mh in args.mh:
        name = 'ew-madloop.csv' if mh == 125 else f'ew-madloop-mh{mh:g}.csv'
        report(Path(name), dict(MW=args.mw, MZ=args.mz, MU_R=args.mu,
                                MT=args.mt, ymt=args.mt, aEWM1=args.alpha_inv, MH=mh))
