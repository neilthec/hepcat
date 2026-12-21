#!/usr/bin/env python3
"""Independent local R2 and complex capture check in the u -> c pilot."""
import argparse
import csv
from pathlib import Path
import re
import shlex
import subprocess
import sys

sys.dont_write_bytecode = True
from quark_pairs import (GRID,compile_probe,generate_log,parameters,read,
                         shifts_for,scan,MASS)


def probe(folder):
    # Repeat the native b and t mass term at the four light-slot
    # gluon bubbles. Their kinematic and color prefixes are identical.
    src = (folder/'mp_helas_calls_ampb_1.f').read_text()
    old = re.findall(r'(?m)^ +CALL MP_R2_GG_1_0\(W.*?,R2_GGQ,AMPL.*$',src)
    if len(old)!=4 or src.count(',R2_GGQ,R2_GGB,')!=1:
        raise ValueError('Unexpected rational gluon bubbles')
    for line,quark in zip(old,'UDCS'):
        revised = line.replace('MP_R2_GG_1_0','MP_R2_GG_1_R2_GG_3_0')
        revised = revised.replace('R2_GGQ,',f'R2_GGQ,\n     $ -6.0E0_16*R2_GGQ*MDL_M{quark}**2,')
        src = src.replace(line,revised)
    (folder/'local.f').write_text(src)
    lines = Path('ut.build').read_text().splitlines()
    cmd, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    cmd[cmd.index('check')] = 'check_rational'
    cmd[cmd.index('mp_helas_calls_ampb_1.o')] = 'local.f'
    cmd.insert(cmd.index('-lcts'),str(Path('shell.o').resolve()))
    subprocess.run(cmd,cwd=folder,check=True)
    generate_log('ut',folder,parameters('u','c',1),4,False,'rational',Path('u-c-rational.raw'))


def run(replay):
    cfg = parameters('u','c',1)
    if not replay:
        folder = compile_probe('ut')
        probe(folder)
    bare,phases = scan('neutral','ut',None,'u','c',1,'shell')
    massive,_ = read(Path('u-c-rational.raw'),'neutral','u','c',1,True)
    missing = sum(cfg[MASS[q]]**2 for q in 'udcs')
    errors = []
    with open('rational.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('energy cosine h1 h2 h3 h4 bare_gg explicit_gg predicted_shift'.split())
        for point in GRID:
            norm = sum(bare[point][()][:3])
            for h,val in bare[point].items():
                if not h:
                    continue
                new = massive[point][h]
                _,ct = shifts_for('neutral','u','c',*point,h,1,missing)
                predicted = ct[-1][-1]
                for j,(x,y) in enumerate(zip(val,new)):
                    errors.append(abs(9*(y-x)-(predicted if j==12 else 0))/norm)
                out.writerow([*point,*h,9*val[12],9*new[12],predicted])
    print('Rational replay residual',max(errors))
    if max(errors)>1.e-11:
        raise ValueError('Mismatch between independent local rational projections')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay',action='store_true')
    run(parser.parse_args().replay)
