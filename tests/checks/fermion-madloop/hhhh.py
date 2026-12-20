#!/usr/bin/env python3
"""Generate the independent complex renormalized MadLoop hh -> hh reference."""
import argparse
import csv
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'sm-loop-madloop'))
from generate import prepare, card_value

PROC = Path('hhhh/SubProcesses/P0_hh_hh')
CARDS = Path('hhhh/Cards')
POINTS = [(210., .3), (250., -.6), (400., .2)]
MH, MW, MZ, MT, AINV = 95., 80.419, 91.188, 173., 132.507


def generate():
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model/'restrict_with_b_mass_no_widths.dat').read_text()
    for key, value in dict(MB=0., ymb=0., epsUV=1.123, epsIR=1.234,
                           MW=MW, MZ=MZ, MH=MH, MT=MT, ymt=MT,
                           aEWM1=AINV, MU_R=MZ).items():
        card = card_value(card, key, value)
    (model/'restrict_hhhh.dat').write_text(card)
    Path('hhhh.mg5').write_text('''set automatic_html_opening False
set auto_update 0
set nb_core 1
set output_dependencies external
set ninja None
set collier None
set gauge Feynman
import model loop_qcd_qed_sm-hhhh
generate h h > h h [virt=QED]
output standalone hhhh -f
quit
''')
    with Path('hhhh.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', 'hhhh.mg5'], stdout=log,
                       stderr=subprocess.STDOUT, check=True)


def compile_probe():
    if '4 Born, 582(+21) loops, 20 R2, 20 UV' not in Path('hhhh.log').read_text():
        raise ValueError('Unexpected process contents')
    code = (PROC/'loop_matrix.f').read_text()
    for match in ('NBORNAMPS=4)', 'NLOOPS=582, NLOOPGROUPS=63, NCTAMPS=40)', 'DATA IDEN/ 2/'):
        if match not in code:
            raise ValueError('Unexpected process layout for '+match)
    if 'JAMP(1,1) = AMP(1)+AMP(2)+AMP(3)+AMP(4)' not in (PROC/'born_matrix.f').read_text():
        raise ValueError('Unexpected Born color projection')
    for name in ('Num', 'Denom'):
        file = PROC.parent/'MadLoop5_resources'/f'ML5_0_Color{name}Factors.dat'
        rows = [line.split() for line in file.read_text().splitlines()]
        if len(rows) != 622 or any(len(row) != 4 or len(set(row)) != 1 for row in rows):
            raise ValueError('Expected a common projection onto the four Born terms')
        if any(row[0] != '1' for row in rows[:40]):
            raise ValueError('Expected unit R2 and UV color factors')
    source = PROC/'CT_interface.f'
    text = source.read_text()
    old = '      RES(1)=NORMALIZATION*2.0D0*DBLE(RES(1))'
    new = '      CALL HHHHSAVE(ID,RES,NORMALIZATION)\n'+old
    if text.count(old) != 1:
        raise ValueError('Expected one CutTools projection')
    if new not in text:
        source.write_text(text.replace(old, new))
    shutil.copyfile(HERE/'hhhh.f', PROC/'check_sa.f')
    with Path('hhhh.make.log').open('w') as log:
        subprocess.run(['make', '-j1', 'check'], cwd=PROC, check=True,
                       stdout=log, stderr=subprocess.STDOUT)


def evaluate(scale=MZ, mode=4, reflection=1):
    params = CARDS/'MadLoopParams.dat'
    text = params.read_text()
    for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                           UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                           CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools='.FALSE.').items():
        text, n = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
        if n != 1:
            raise ValueError('Expected one '+key)
    params.write_text(text)
    card = CARDS/'param_card.dat'
    text = card.read_text()
    for key, value in dict(MW=MW, MZ=MZ, MH=MH, MT=MT, ymt=MT, aEWM1=AINV,
                           MU_R=scale, epsUV=1, epsIR=1).items():
        text = card_value(text, key, value)
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    card.write_text(text)
    points = [(e, c*reflection) for e, c in POINTS]
    data = ''.join(f'{e} {c}\n' for e, c in points)
    output = subprocess.check_output(['./check'], cwd=PROC, input=data, text=True)
    Path(f'hhhh-{scale}-{mode}-{reflection}.log').write_text(output)
    mass_data = [line.split()[1:] for line in output.splitlines() if line.startswith('MASS ')]
    if len(mass_data) != 1 or list(map(float, mass_data[0])) != [MH, scale]:
        raise ValueError('Unexpected model inputs')
    rows = []
    for line in output.splitlines():
        if not line.startswith('HH '):
            continue
        values = list(map(float, line.split()[1:]))
        status, e, c, b2, r0, r1, r2, b, bi, re0, im0, re1, im1, re2, im2 = values
        if not all(map(math.isfinite, values)) or status != (120 if mode == 4 else 110):
            raise ValueError('Invalid MadLoop result '+line)
        s = e*e
        h = MH*MH
        t = -.5*(s-4*h)*(1-c)
        u = 4*h-s-t
        v2 = MW**2*(1-(MW/MZ)**2)*AINV/math.pi
        born = -3*h/v2*(1+3*h*(1/(s-h)+1/(t-h)+1/(u-h)))
        # MadLoop returns the squared tree and the interference divided by 2!.
        if max(map(abs, [b-born, bi, b2-b*b/2, r0-b*re0, r1-b*re1, r2-b*re2,
                         re1, im1, re2, im2])) > 1e-10:
            raise ValueError('Born, interference or pole check failed '+line)
        rows.append([e, c, b, re0, im0, re1, im1, re2, im2])
    if [(r[0], r[1]) for r in rows] != points:
        raise ValueError('Incomplete sample')
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('madgraph', type=Path)
    parser.add_argument('ufo', type=Path)
    parser.add_argument('--reuse', action='store_true')
    args = parser.parse_args()
    if not args.reuse:
        prepare(args.madgraph.resolve(), args.ufo.resolve())
        generate()
    compile_probe()
    rows = evaluate()
    for label, other in [('permutation', evaluate(reflection=-1)),
                         ('double reduction', evaluate(mode=1)),
                         ('scale', evaluate(scale=MT))]:
        error = max(abs(complex(*r[3:5])-complex(*o[3:5])) for r, o in zip(rows, other))
        print(label, 'maximum absolute difference', error)
        if error > 1e-10:
            raise ValueError('Failed '+label+' check')
    with Path('hhhh.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow('sqrt_s cos born finite_re finite_im pole_re pole_im double_pole_re double_pole_im'.split())
        writer.writerows(rows)
