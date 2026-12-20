#!/usr/bin/env python3
"""Read quark counterterms from a standalone MadLoop model, without HEPCAT."""
import argparse
import csv
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'sm-loop-madloop'))
from generate import prepare, card_value

CASES = [
    # mt, mh, mw, mz, scale, alpha^{-1}
    (173., 125., 80.419, 91.188, 91.188, 132.507),
    (173., 140., 80.419, 91.188, 91.188, 132.507),
    (173., 125., 80.419, 91.188, 173., 132.507),
    (159., 119., 78.5, 92.5, 150., 128.),
]
FIELDS = ['TMASS_UV_EW', 'TWCFT_UV_EW_L', 'TWCFT_UV_EW_R', 'TMASS_UV', 'UV_YUK_T']


def generate(doublet):
    mb = 4.7 if doublet else 0.
    run = 'doublet' if doublet else 'top'
    output = 'doublet' if doublet else 'ct'
    tag = 'doublet' if doublet else 'topct'
    bottom = '''add process b b~ > h h [virt=QED]
add process b b~ > h h [virt=QCD]
''' if doublet else ''
    folder = Path('MG/models/loop_qcd_qed_sm')
    card = (folder/'restrict_with_b_mass_no_widths.dat').read_text()
    # Keep independent UV and IR switches in the restricted model.
    for key, value in dict(MB=mb, ymb=mb, epsUV=1.123, epsIR=1.234, MW=80.419,
                           MH=125, MZ=91.188, MT=173, ymt=173, aEWM1=132.507,
                           MU_R=91.188).items():
        card = card_value(card, key, value)
    (folder/f'restrict_{tag}.dat').write_text(card)
    Path(run+'.mg5').write_text(f'''set automatic_html_opening False
set auto_update 0
set nb_core 1
set output_dependencies external
set ninja None
set collier None
set gauge Feynman
import model loop_qcd_qed_sm-{tag}
generate t t~ > h h [virt=QED]
add process t t~ > h h [virt=QCD]
{bottom}output standalone {output} -f
quit
''')
    with Path(run+'.log').open('w') as out:
        subprocess.run(['MG/bin/mg5_aMC', run+'.mg5'], check=True, stdout=out,
                       stderr=subprocess.STDOUT)


def compile_probe(doublet):
    model = 'doublet' if doublet else 'ct'
    log = Path('doublet.log' if doublet else 'top.log').read_text()
    content = '319(+3) loops, 20 R2' if doublet else '285(+3) loops, 18 R2'
    for expected in [f'3 Born, {content}, 18 UV', '3 Born, 9 loops, 7 R2, 26 UV']:
        if log.count(expected) != (2 if doublet else 1):
            raise ValueError('Unexpected MadLoop process contents')
    source = """      program topct
      implicit none
      include 'input.inc'
      call setpara('./param_card.dat')
"""
    for key in FIELDS:
        fmt = '2' if key.startswith('UV_YUK_') else '4'
        source += f"""      write(*,'(A,{fmt}ES30.17E3)') 'CT {key} ',
     & MDL_{key}_1EPS_,
     & MDL_{key}_FIN_
"""
    Path('topct.f').write_text(source + '      end\n')
    subprocess.run(['gfortran', '-ffixed-line-length-132', f'-I{model}/Source/MODEL',
                    'topct.f', f'{model}/lib/libmodel.a', '-o', 'topct'], check=True)


def read_card(point, uv, ir):
    mt, mh, mw, mz, scale, ainv, *mb = point
    cards = Path('doublet/Cards' if mb else 'ct/Cards')
    bottom = dict(MB=mb[0], ymb=mb[0]) if mb else {}
    card = (cards/'param_card.dat').read_text()
    for key, value in dict(MT=mt, ymt=mt, MH=mh, MW=mw, MZ=mz, aEWM1=ainv,
                           MU_R=scale, epsUV=uv, epsIR=ir, aS=.118, **bottom).items():
        card, n = re.subn(r'(?m)^( +\d+ +)\S+( +# '+key+r'(?: .*)?)$',
                          lambda match: match[1]+format(value, '.16g')+match[2], card)
        if n != 1:
            raise ValueError('Expected one '+key)
    with TemporaryDirectory(dir='.') as d:
        shutil.copyfile(cards/'ident_card.dat', Path(d)/'ident_card.dat')
        (Path(d)/'param_card.dat').write_text(card)
        result = subprocess.check_output([str(Path('topct').resolve())], cwd=d, text=True)
    values = {}
    for line in result.splitlines():
        if not line.startswith('CT '):
            continue
        _, key, *entries = line.split()
        data = list(map(float, entries))
        if not all(map(math.isfinite, data)):
            raise ValueError('Nonfinite coefficient in '+line)
        if key.startswith('UV_YUK_'):
            pole, finite = data
        else:
            re_pole, im_pole, re_fin, im_fin = data
            if key in ('TMASS_UV', 'BMASS_UV'):
                if re_pole or re_fin:
                    raise ValueError('Expected pure imaginary QCD mass vertex')
                pole, finite = im_pole, im_fin
            else:
                if im_pole or im_fin:
                    raise ValueError('Expected zero-width EW model in '+line)
                pole, finite = re_pole, re_fin
        values[key] = pole, finite
    if list(values) != FIELDS:
        raise ValueError('Missing MadLoop fields in\n'+result)
    return values


def compute(doublet):
    extra = ['mb'] if doublet else []
    yield ['mt', 'mh', 'mw', 'mz', 'mu', 'alpha_inv', *extra, 'parameter', 'pole00', 'pole10', 'pole11', 'finite']
    points = [(*CASES[0], b) for b in [4.7, 20., 40.]] if doublet else CASES
    for point in points:
        off = read_card(point, 0, 0)
        uv = read_card(point, 1, 0)
        full = read_card(point, 1, 1)
        for key, (pole, finite) in uv.items():
            if full[key][1] != finite or off[key][1] != finite:
                raise ValueError('Finite part changed with a pole switch for '+key)
            yield [*point, key, off[key][0], pole, full[key][0], finite]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('madgraph', type=Path)
    parser.add_argument('ufo', type=Path)
    parser.add_argument('--reuse', action='store_true')
    args = parser.parse_args()
    if not args.reuse:
        prepare(args.madgraph.resolve(), args.ufo.resolve())
    for doublet in [False, True]:
        if doublet:
            FIELDS.extend(['DMB_BMASS_UV_EW', 'BWCFT_UV_EW_L', 'BWCFT_UV_EW_R',
                           'BMASS_UV', 'UV_YUK_B'])
        if not args.reuse:
            generate(doublet)
        compile_probe(doublet)
        rows = list(compute(doublet))
        filename = 'doublet.csv' if doublet else 'top.csv'
        with Path(filename).open('w', newline='') as out:
            csv.writer(out, lineterminator='\n').writerows(rows)
        print('Wrote', len(rows)-1, 'MadLoop coefficients to', filename)
