#!/usr/bin/env python3
"""Independent MadEvent survey for a a > a a at sqrt(s) = m = mu = 1 GeV."""
import math
from pathlib import Path
import re
import shutil
import subprocess

from scan import edit, set_mass_and_coupling


def prepare(project):
    cards = project/'Cards'
    set_mass_and_coupling(cards)
    shutil.copyfile(cards/'param_card.dat', project/'bin/internal/ufomodel/param_card.dat')
    values = dict(lpp1=0, lpp2=0, ebeam1=.5, ebeam2=.5, pta=0., etaa=-1.,
                  draa=0., use_syst='False', iseed=1208, nevents=100, nhel=0,
                  pdlabel='none', fixed_ren_scale='True', scale=1.)
    for key, value in values.items():
        edit(cards/'run_card.dat', r'(?i)^[ \t]*\S+([ \t]*=[ \t]*'+key+r'\s)',
             lambda m: '  '+str(value)+m[1])
    # Keep MadLoop's stability check and multiprecision rescue enabled.
    for key, value in [('MLReductionLib','1'), ('HelicityFilterLevel','0'),
                       ('UseLoopFilter','.FALSE.'), ('CTModeInit','1'),
                       ('CTModeRun','-1'), ('MLStabThres','1.0d-3')]:
        edit(cards/'MadLoopParams.dat', r'^#'+key+'\n.*$', '#'+key+'\n'+value)
    with (cards/'me5_configuration.txt').open('a') as out:
        out.write('\nautomatic_html_opening = False\nrun_mode = 0\nnb_core = 1\n')
    (project/'sim').write_text(
        'survey run_stable --points=180 --iterations=3 --accuracy=0.001 -f\nquit\n')


def run(project):
    log = project/'survey.log'
    with log.open('w') as out:
        subprocess.run(['./bin/madevent','sim'], cwd=project, stdout=out,
                       stderr=subprocess.STDOUT, check=True)
    if 'End survey' not in log.read_text():
        raise RuntimeError('Incomplete survey. Check '+str(log))
    result, = project.glob('SubProcesses/P*/G1/results.dat')
    data = result.read_text()
    row = data.splitlines()[0].split()
    sigma, error = map(float,row[:2])
    if not (math.isfinite(sigma) and math.isfinite(error) and sigma>0 and error>0):
        raise ValueError('Invalid integration result '+str(result))
    print('Native MadEvent aaaa [pb]', sigma, '+/-', error)
    print('MadLoop evaluations', re.search(r'<n_evals>\s*(\d+)',data)[1])
    shutil.copyfile(result, 'light.dat')


if __name__ == '__main__':
    folder = Path("ME_light")
    prepare(folder)
    run(folder)
