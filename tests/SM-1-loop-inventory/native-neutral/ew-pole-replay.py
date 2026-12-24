#!/usr/bin/env python3
"""Replay original and mass-shell projected RAMBO points in an isolated copy."""
import argparse
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from ew_isr import PROJECTED_DRIVER, project_pair


def rows(text):
    counts = re.search(r'PASSING THE CHECK\s+(\d+)\s+NUMBER OF POINTS FAILING THE CHECK\s+(\d+)',text)
    passed = re.findall(r'^\s*(PASSED|FAILED)\s+(\S+)', text, re.M)
    if not counts or len(passed)!=20 or tuple(map(int,counts.groups()))!=(
            sum(a=='PASSED' for a,_ in passed),sum(a=='FAILED' for a,_ in passed)):
        raise ValueError('Missing 20-point native pole totals')
    if any(abs(float(e)-1e-5)>1e-15 for _,e in passed):
        raise ValueError('Expected the original native tolerance')
    return [i+1 for i,(a,_) in enumerate(passed) if a=='FAILED']


def run(sub, inputs, seed):
    rand = sub.parent/'randinit'
    if rand.is_symlink() or (sub/'randinit').resolve()!=rand:
        raise ValueError('Unexpected native seed file')
    rand.write_text(f'r={seed}')
    proc=subprocess.run(['make','-j1','check_poles'],cwd=sub,text=True,
                        stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if proc.returncode:
        raise ValueError(proc.stdout[-2000:])
    text=subprocess.check_output(['./check_poles'],cwd=sub,text=True,
                                 input=inputs,stderr=subprocess.STDOUT,timeout=180)
    failed=rows(text)
    points=re.findall(r'^\s*MLPROBE\s+(.+)$',text,re.M)
    poles=re.findall(r'COEFFICIENT SINGLE POLE:\s+MadFKS:\s+(\S+)\s+OLP:\s+(\S+)',text)
    if len(points)!=20 or len(poles)!=20 or f'with seed' not in text:
        raise ValueError('Expected twenty measured samples')
    result={}
    for i,(line,pole) in enumerate(zip(points,poles)):
        status,accuracy,finite,*point=line.split()
        if len(point)!=16:
            raise ValueError('Missing phase-space point')
        result[i+1]=dict(ret_code=int(status),accuracy=float(accuracy),finite=float(finite),
                         p=list(map(float,point)),madfks=float(pole[0]),madloop=float(pole[1]))
    return failed,result


def replay(folder):
    folder=folder.resolve()
    proc,=(folder/'SubProcesses').glob('P0_*')
    original=(proc/'check_poles.log').read_text()
    failed=rows(original)
    seed=int(re.search(r'with seed\s+(\d+)',original)[1])
    inputs=(folder/'check_poles_input.txt').read_text()
    if inputs.split()!=['20','-1']:
        raise ValueError('Expected the default 20-point test')
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp).resolve()
        for item in ('SubProcesses','Source','Cards','lib'):
            shutil.copytree(folder/item,root/item,symlinks=True,
                            ignore=shutil.ignore_patterns('all_G*'))
        sub=root/'SubProcesses'/proc.name
        path=root/'SubProcesses/BinothLHA.f'
        if path.is_symlink() or (sub/'BinothLHA.f').resolve()!=path:
            raise ValueError('Require a private Binoth driver')
        src=path.read_text()
        key='C        look for orders which match the nlo order constraint'
        if src.count(key)!=1:
            raise ValueError('Unexpected pole evaluation')
        path.write_text(src.replace(key,"""         print *, 'MLPROBE ',ret_code,accuracies(0),
     $        virt_wgts(1,1),p
"""+key))
        driver=root/'SubProcesses/check_poles.f'
        if driver.is_symlink() or (sub/'check_poles.f').resolve()!=driver:
            raise ValueError('Require a private pole driver')
        source=driver.read_text()
        projected=PROJECTED_DRIVER in source
        if projected:
            driver.write_text(source.replace(PROJECTED_DRIVER,
                           '                  p_born(3,2) = -p_born(3,1)\n              endif'))
        before,old=run(sub, inputs, seed)
        project_pair(root)
        if projected and driver.read_text()!=source:
            raise ValueError('Failed to recover original projected driver')
        after,new=run(sub, inputs, seed)
        if failed!=(after if projected else before):
            raise ValueError('Failed to reproduce original results')
        for i in sorted(set(before+after)):
            print(json.dumps(dict(export=str(folder),seed=seed,index=i,
                              original=old[i],projected=new[i],remaining=after)),flush=True)
        return not after


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('export',nargs='+',type=Path)
    args=parser.parse_args()
    if not all([replay(folder) for folder in args.export]):
        raise SystemExit('Some native poles are still unresolved')
