#!/usr/bin/env python3
"""Generate independent MadGraph tree checks for crossed QCD radiation."""
import csv
import os
from pathlib import Path
import re
import subprocess
import sys
from math import isfinite

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent / 'sm-current-madloop'))
from compare import prepare, MZ, MW, ALPHA, ALPHAS


def export(mg):
    prepare(mg, with_loops=False)
    Path('tree.mg5').write_text('''set automatic_html_opening False
set auto_update 0
set nb_core 1
set output_dependencies external
import model loop_sm-no_widths
generate u u~ > z g
add process u g > z u
output standalone tree -f
quit
''')
    with Path('tree.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', 'tree.mg5'], stdout=log,
                       stderr=subprocess.STDOUT,check=True)
    if not Path('tree/Cards/param_card.dat').is_file():
        raise RuntimeError('Export failed. Review tree.log.')


def sample(channel, folder, point, i):
    run = subprocess.run(['./check'], input='%s %s\n' % point, cwd=folder,
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(f'{channel}-{i}.raw').write_text(run.stdout)
    run.check_returncode()
    line, = [x for x in run.stdout.splitlines() if x.startswith('CROSS')]
    values = list(map(float, line.split()[1:]))
    if not all(map(isfinite, values)):
        raise ValueError('Invalid MadGraph output')
    energy, mz, mw, alpha_s, cosine, born = values
    if (energy, cosine) != point or born<=0:
        raise ValueError('Invalid MadGraph point')
    if max(abs(a-b) for a,b in zip((mz,mw,alpha_s),(MZ,MW,ALPHAS)))>1e-10:
        raise ValueError('Unexpected masses or coupling')
    return [channel,energy,mz,mw,ALPHA,alpha_s,cosine,born]


def run():
    os.environ.update(HOME=str(Path('home').resolve()),MAKEFLAGS='-j1',
                      OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    if len(sys.argv)==2:
        export(Path(sys.argv[1]).resolve(strict=True))
    elif len(sys.argv)!=1 or not Path('tree/Cards/param_card.dat').is_file():
        raise ValueError('Provide the MG5 path in a fresh scratch directory')
    card = Path('tree/Cards/param_card.dat').read_text()
    if not re.search(r'(?m)^ +1 +1\.325070e\+02 +# aEWM1',card):
        raise ValueError('Unexpected alpha')
    if any(float(line.split()[2]) for line in card.splitlines() if line.startswith('DECAY ')):
        raise ValueError('Expected zero widths')
    points = [(energy,c) for energy in (120.,250.,600.)
              for c in (-.999999,-.9999,-.72,.13,.83,.9999,.999999)]
    points += [(MZ*(1+d),c) for d in (.1,.01,.001,.0001,.00001)
               for c in (-.61,.23)]
    rows=[]
    for channel,suffix,average in (('uU','uux_zg',36),('ug','ug_zu',96)):
        folder, = Path('tree/SubProcesses').glob('P*_'+suffix)
        src = (folder/'matrix.f').read_text()
        if f'DATA IDEN/{average}/' not in src:
            raise ValueError('Unexpected spin or color averaging')
        (folder/'check_sa.f').write_text((HERE/'crossed.f').read_text())
        with Path(channel+'.build').open('w') as f:
            subprocess.run(['make','-j1','check'],cwd=folder,check=True,
                           stdout=f,stderr=subprocess.STDOUT)
        for i,point in enumerate(points):
            rows.append(sample(channel,folder,point,i))
    with Path('real.csv').open('w') as fp:
        out=csv.writer(fp,lineterminator='\n')
        out.writerow('channel energy mz mw alpha alpha_s cosine born'.split())
        out.writerows(rows)


if __name__=='__main__':
    run()
