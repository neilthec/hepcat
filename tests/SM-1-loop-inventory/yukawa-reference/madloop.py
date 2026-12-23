#!/usr/bin/env python3
"""Independent massive-QCD MadLoop probe for the Yukawa counterterm."""
import argparse
import csv
import math
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
CHECKS = HERE.parents[1]/'checks'
for source in ['pair-gluon-madloop', 'sm-loop-madloop']:
    sys.path.insert(0,str(CHECKS/source))
from generate import prepare
from pairs import decays, generate_log, GS, GROUPS, MASS, physical

MU_Y = 500.
INPUT = physical.inputs()
with (HERE.parent/'yukawa-inputs/crundec.tsv').open() as file:
    RUNNING, = [row for row in csv.DictReader(file,delimiter='\t')
                if float(row['scale_GeV']) == MU_Y]


def ratios(field):
    mass = INPUT[MASS[field]]
    return (1.,.7,float(RUNNING[field+'_GeV'])/mass)


def grid(field):
    return ((400. if field=='t' else 300.,.3),(500.,-.4),(800.,.27))


def msbar_ufo():
    # Fresh private copy. Keep the UV pole and the mass counterterm intact.
    src = Path('MG/models/loop_sm')
    dst = src.with_name('loop_yukawa')
    shutil.copytree(src,dst,ignore=shutil.ignore_patterns('*.pkl','*.pyc','__pycache__'))
    target = dst/'CT_parameters.py'
    text = target.read_text()
    for flavor in 'bt':
        mass = 'M'+flavor.upper()
        start = text.index('UV_yuk_'+flavor+' = CTParameter(')
        end = text.index('texname',start)
        block = text[start:end]
        old = (f'cond({mass},0.0,-(1.0/2.0)*((G**2)/(16.0*cmath.pi**2))'
               f'*CF*(-3.0*reglog({mass}**2/MU_R**2)+4.0)*2.0)')
        # Minimal subtraction at mu_y. This finite piece vanishes at mu_R=mu_y.
        new = f'3.0*CF*G**2/(16.0*cmath.pi**2)*reglog({MU_Y**2}/MU_R**2)'
        if block.count(old)!=1:
            raise ValueError('Unexpected MadLoop Yukawa counterterm')
        text = text[:start]+block.replace(old,new)+text[end:]
    target.write_text(text)


def export(process,slot,scheme):
    model = 'loop_sm'
    if scheme=='ms':
        msbar_ufo()
        model = 'loop_yukawa'
    initial = ' '.join(process.lower())
    card = Path('export.mg5')
    card.write_text(f'''set nb_core 1
set auto_update 0
set automatic_html_opening False
set output_dependencies external
set ninja None
set collier None
import model {model}
generate {initial} > {slot} {slot}~ QED=2 QCD=0 [virt=QCD]
output standalone loop
quit
''')
    with Path('export.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC','-s',str(card)],check=True,stdout=log,
                       stderr=subprocess.STDOUT)
    folder, = Path('loop/SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if f'Process: {initial} > {slot} {slot}~ ' not in source:
        raise ValueError('Unexpected MadLoop process')
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.f').write_text((HERE/'virtual.f').read_text().replace('@PREFIX@',prefix))
    with Path('loop.build').open('w') as log:
        for cwd,target in ((Path('loop/Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    return folder


def link_probe(folder):
    # As in tests/checks/pair-gluon-madloop/pairs.py, keep the logarithm's
    # argument in quadruple precision when discarding its imaginary part.
    src = Path('loop/Source/MODEL/model_functions.f')
    text = src.read_text()
    start = text.index('COMPLEX*32 FUNCTION MP_REGLOG(ARG_IN)')
    stop = text.index('COMPLEX*32 FUNCTION MP_REGLOGP(ARG_IN)',start)
    old = 'ARG=CMPLX(REAL(ARG,KIND=16),0.0E0_16)'
    if text[start:stop].count(old)!=1:
        raise ValueError('Unexpected generated MP_REGLOG')
    typed = Path('logs_quad.f').resolve()
    typed.write_text(text[:start]+text[start:stop].replace(old,old[:-1]+',KIND=16)')+text[stop:])
    # The same on-shell repair for roundoff as in the existing massive tests.
    cmd, = [shlex.split(line) for line in Path('loop.build').read_text().splitlines()
            if '-o check check_sa.o ' in line]
    obj = typed.with_suffix('.o')
    subprocess.run([cmd[0],'-fPIC','-ffixed-line-length-132','-c',str(typed),'-o',str(obj)],
                   cwd=src.parent,check=True)
    cmd.insert(cmd.index('-lmodel'),str(obj))
    decays.build_shell(cmd[0])
    cmd.insert(cmd.index('-lcts'),str(Path('shell.o').resolve()))
    cmd[cmd.index('check')] = 'check_typed'
    subprocess.run(cmd,cwd=folder,check=True)


def run(folder,process,slot,field,ratio):
    mass = INPUT[MASS[field]]
    par = {k:INPUT[k] for k in ('MZ','MU_R','MH','aEWM1')}
    par['aS'] = GS**2/(4*math.pi)
    par['Gf'] = math.pi/(math.sqrt(2)*INPUT['MW']**2*(1-INPUT['MW']**2/par['MZ']**2)*par['aEWM1'])
    par[MASS[slot]] = mass
    par['ym'+slot] = mass*ratio
    # The LHA reader accepts only 20 characters per number.
    par = {k:float(format(x,'.14g')) if len(repr(x))>20 else x for k,x in par.items()}
    raw = Path(f'{field}-{ratio}.raw')
    generate_log('loop',folder,par,4,False,'typed',raw,grid=grid(field))
    text = raw.read_text()
    if 'is unstable' in text:
        raise ValueError('Unstable reduction in '+str(raw))
    row, = [line for line in text.splitlines() if line.startswith('INPUT')]
    target = [0. if process=='Ah' else par['MH'],par['MH'],mass,mass,
              par['MZ'],INPUT['MW'],par['MH'],par['MU_R'],GS]
    if any(not math.isclose(float(a),b,rel_tol=5.e-13)
           for a,b in zip(row.split()[1:],target,strict=True)):
        raise ValueError('Incorrect card settings '+row)
    results = [line.split()[1:] for line in text.splitlines() if line.startswith('RESULT')]
    for values,point in zip(results,grid(field),strict=True):
        energy,c,born,re_part,pole,double,status = map(float,values)
        if (status!=120 or (energy,c)!=point or not all(map(math.isfinite,(born,re_part,pole)))
                or double!=0 or born<=0):
            raise ValueError('Unexpected MadLoop result '+str(values))
        yield (process,field,energy,c,par['MU_R'],MU_Y,ratio,born,re_part,pole,double)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('channel',choices=['hhb','hht','Ahb','Aht'])
    p.add_argument('scheme',choices=['os','ms'])
    p.add_argument('--mg',type=Path,required=True)
    p.add_argument('--ufo',type=Path,required=True)
    args = p.parse_args()
    slot,process = args.channel[-1],args.channel[:2]
    prepare(args.mg.resolve(),args.ufo.resolve())
    folder = export(process,slot,args.scheme)
    link_probe(folder)
    with Path('raw.csv').open('w') as raw:
        writer = csv.writer(raw,lineterminator='\n')
        for field in GROUPS[slot]:
            for ratio in ratios(field):
                writer.writerows(run(folder,process,slot,field,ratio))


if __name__=='__main__':
    main()
