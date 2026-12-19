"""Compare HEPCAT real radiation with unmodified MadGraph standalone trees."""
import argparse
import csv
import ctypes as ct
from math import isfinite, sqrt
import os
from pathlib import Path
import re
import subprocess

from compare import ALPHA, ALPHAS, GROUPS, MODELS, MW, MZ, prepare


POINTS = ((2/3,2/3), (.75,.5), (.5,.75), (.8,.88), (.44,.94), (.91,.96))


def generate(group):
    commands = ['set automatic_html_opening False', 'set auto_update 0',
                'set nb_core 1', 'set group_subprocesses False',
                'set gauge Feynman', 'import model sm-no_widths']
    for i,(process,_) in enumerate(GROUPS[group].values()):
        commands.append(('add process ' if i else 'generate ')+process+' g')
    commands.extend(['output standalone '+group+' -f','quit'])
    script = Path(group+'.mg5')
    script.write_text('\n'.join(commands)+'\n')
    log = Path(group+'.log')
    with log.open('w') as out:
        subprocess.run(['MG/bin/mg5_aMC', script.name], check=True,
                       stdout=out, stderr=subprocess.STDOUT)
    if '3 processes with 6 diagrams' not in log.read_text():
        raise ValueError('Unexpected diagram content. See '+log.name)


def madgraph(folder, mode, mass, x1, x2, index):
    # Work in the parent rest frame. The quark lies on the x axis.
    e1, e2 = mass*x1/2, mass*x2/2
    cosine = 1-2*(x1+x2-1)/(x1*x2)
    px, py = e2*cosine, e2*sqrt(1-cosine*cosine)
    p = ((mass,0,0,0), (e1,e1,0,0), (e2,px,py,0), (mass-e1-e2,-e1-px,-py,0))
    momenta = ''.join(' '.join(map(str,row))+'\n' for row in p)
    (folder/'PS.input').write_text(momenta)
    run = subprocess.run(['./check'], cwd=folder, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT)
    Path(f'{mode}-{index}.raw').write_text(momenta+run.stdout)
    run.check_returncode()
    match, = re.findall(r'Matrix element =\s*(\S+)\s+GeV\^\s*0',run.stdout)
    return float(match)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mg5', type=Path, help='Generate in an empty working directory')
    parser.add_argument('--engine', type=Path, required=True, help='hepcat-sm-current executable')
    parser.add_argument('--provider', type=Path, required=True, help='libhepcat_sm_current')
    args = parser.parse_args()
    engine = args.engine.resolve(strict=True)
    weight = ct.CDLL(str(args.provider.resolve(strict=True))).hepcat_current_real
    weight.argtypes = [ct.c_double]*6+[ct.c_int]
    weight.restype = ct.c_double
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1')
    if args.mg5:
        prepare(args.mg5.resolve(strict=True),with_loops=False)
    elif not all(Path(group,'SubProcesses').is_dir() for group in GROUPS):
        parser.error('Run in a generated tree directory or supply --mg5 in an empty one')
    with Path('real.csv').open('w',newline='') as out:
        table = csv.writer(out)
        table.writerow('channel mass x1 x2 Born MadGraph HEPCAT relative'.split())
        for group, channels in GROUPS.items():
            if args.mg5:
                generate(group)
            for mode,(_,suffix) in channels.items():
                folder, = Path(group,'SubProcesses').glob('P*_'+suffix+'g')
                if not re.search(r'DATA IDEN/\s*3/',(folder/'matrix.f').read_text()):
                    raise ValueError('Unexpected vector spin average')
                if args.mg5:
                    with Path(mode+'.build').open('w') as log:
                        subprocess.run(['make','-j1','check'], cwd=folder, check=True,
                                       stdout=log, stderr=subprocess.STDOUT)
                mass = MZ if mode.startswith('z') else MW
                command = [engine,MODELS,mode,*map(str,(MZ,MW,ALPHA,ALPHAS)),'--terms']
                born = float(subprocess.check_output(command,text=True).split()[2])
                worst = 0.
                for i,(x1,x2) in enumerate(POINTS):
                    reference = madgraph(folder,mode,mass,x1,x2,i)
                    computed = weight(x1,x2,born,mass,ALPHAS,0.,1)
                    if not all(isfinite(x) and x>0 for x in (born,reference,computed)):
                        raise ValueError(f'Invalid matrix element at {mode} {x1} {x2}')
                    error = abs(reference-computed)/reference
                    table.writerow([mode,mass,x1,x2,born,reference,computed,error])
                    worst = max(worst,error)
                    if error > 1e-10:
                        raise ValueError(f'Real mismatch at {mode} {x1} {x2}, relative {error}')
                print(f'{mode:9} {len(POINTS)} tree points   largest relative error {worst:.4g}',
                      flush=True)


if __name__=='__main__':
    main()
