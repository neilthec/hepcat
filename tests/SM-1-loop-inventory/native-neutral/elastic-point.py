#!/usr/bin/env python3
"""Validate native MadFKS gg→gg virtual weights at the three standalone points."""
import argparse
import csv
import math
from pathlib import Path
import re
import runpy
import shutil
import subprocess
import tempfile

from elastic_ct import HERE, op, routine

DRIVER=runpy.run_path(str(HERE.parent/'native-yukawa/ew-point.py'))
CSV=HERE.parents[1]/'checks/gluon-elastic-madloop/averaged.csv'


def point(sub,row,qp,divisor=2):
    e,c,mu=[row[k] for k in ('energy','cosine','mu')]
    text=subprocess.check_output(['./ew-point'],cwd=sub,text=True,timeout=180,
                        input=f'{e} {c} {mu}\n1\n-1\n',stderr=subprocess.STDOUT)
    (sub/f'ew-point-{e}.log').write_text(text)
    points=re.findall(r'(?m)^\s*POINT\s+(\S+)\s+(\S+)\s+(\d+)',text)
    coeff=re.findall(r'COEFFICIENT (SINGLE|DOUBLE) POLE:\s+MadFKS:\s+\S+\s+OLP:\s+(\S+)',text)
    if len(points)!=1 or not re.search(r'NUMBER OF POINTS PASSING THE CHECK\s+1\b',text):
        raise ValueError('The native point failed the pole check')
    b,v,status=points[0]
    if int(status)//100 not in (2,3) or (qp and int(status)//10!=32):
        raise ValueError('Unexpected MadLoop status '+status)
    pole=dict(coeff)
    if set(pole)!={'SINGLE','DOUBLE'}:
        raise ValueError('Missing pole coefficients')
    reference=[float(row[k]) for k in ('born','ir2_re','ir_re','re')]
    # Restore the symmetry divisor included by native MadFKS.
    errors=[abs(divisor*float(a)-r)/reference[0]
            for a,r in zip((b,pole['DOUBLE'],pole['SINGLE'],v),reference)]
    if not all(math.isfinite(x) and x<tol for x,tol in zip(errors,(1e-9,1e-8,1e-8,1e-5))):
        raise ValueError(f'Virtual coefficient failed at {e}, {c}, errors {errors}')
    return e,c,status,*errors


def replay(folder,qp):
    original=folder.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix='gg-point-') as tmp:
        dst=Path(tmp)
        for d in ('Source','SubProcesses','Cards','lib'):
            shutil.copytree(original/d,dst/d,symlinks=True,ignore=shutil.ignore_patterns('all_G*'))
        sub=dst/'SubProcesses/P0_gg_gg'
        if routine() not in (sub/'BinothLHA.f').read_text():
            raise ValueError('Unexpected native local terms')
        with CSV.open() as table:
            rows=list(csv.DictReader(table))
        if len(rows)!=3:
            raise ValueError('Missing standalone MadLoop records')
        try:
            DRIVER['build'](sub,qp,gs=float(op.GS))
            print('E cosine status |dBorn|/B |ddouble|/B |dsingle|/B |dfinite|/B')
            for row in rows:
                print(*point(sub,row,qp),flush=True)
        except Exception:
            logs=Path(tempfile.mkdtemp(dir=original.parent,prefix='gg-point-failed-'))
            for path in sub.glob('ew-point-*.log'):
                shutil.copyfile(path,logs/path.name)
            print('Logs in',logs)
            raise


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('export',type=Path,help='Path to a completed refGG export')
    p.add_argument('--qp',action='store_true',help='Request quadruple precision rescue')
    args=p.parse_args()
    replay(args.export,args.qp)
