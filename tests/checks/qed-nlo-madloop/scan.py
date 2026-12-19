#!/usr/bin/env python3
"""Evaluate massive one-flavor QED virtual scattering without an FKS host."""
import argparse
import math
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np

cases = {"inv":"aaeE", "ann":"eEaa", "com":"eaea", "ee":"eeee", "ep":"eEeE"}
source = Path(__file__).resolve().parent


def cm_momenta(labels, cosine):
    s = 2.5**2
    def pair(legs, z):
        a, b = (float(c!='a') for c in legs)
        E = (s+a-b)/5
        p = math.sqrt(E*E-a)
        x = p*math.sqrt(1-z*z)
        return [E,x,0,p*z, 2.5-E,-x,0,-p*z]
    return pair(labels[:2],1.)+pair(labels[2:],cosine)


def edit(card, pattern, replacement):
    text,n = re.subn(pattern,replacement,card.read_text(),flags=re.MULTILINE)
    if n!=1:
        raise ValueError(f"Expected a single match of {pattern} in {card}")
    card.write_text(text)


def set_mass_and_coupling(cards):
    for key,value in [('Me','1.0'),('yme','1.0'),('aEWM1','137.035999084')]:
        edit(cards/'param_card.dat',r'^(\s*\d+\s+)\S+(\s+# '+key+r'\s*$)',
             lambda m:m[1]+value+m[2])


def build(folder,p):
    # MG5 3.8.1 includes a minus sign in the external-leg counterterm
    # identifier for the electron. Escape the name, leaving values intact.
    for directory in [folder/'Source/MODEL',p]:
        for file in directory.iterdir():
            if file.is_symlink() or file.suffix not in {'.inc','.f','.f90'}:
                continue
            text = file.read_bytes()
            if b'-_0' in text:
                file.write_bytes(text.replace(b'-_0',b'm_0'))
    cards = folder/'Cards'
    set_mass_and_coupling(cards)
    for key,value in [('MLReductionLib','1'),('HelicityFilterLevel','0'),
                      ('UseLoopFilter','.FALSE.'),('CTModeInit','1'),
                      ('CTModeRun','4'),('WriteOutFilters','.FALSE.')]:
        edit(cards/'MadLoopParams.dat',r'^#'+key+'\n.*$','#'+key+'\n'+value)
    shutil.copyfile(source/'scan.f',p/'check_sa.f')
    with (folder/'build.log').open('w') as log:
        for cwd,target in [(folder/'Source','libmodel'),(p,'check')]:
            subprocess.run(['make','-j1',target],cwd=cwd,stdout=log,
                           stderr=subprocess.STDOUT,check=True)


def scan(name,nodes,reuse,output):
    legs = cases[name]
    folder = Path("P_"+name)
    p, = folder.glob('SubProcesses/P0_*')
    if not reuse:
        build(folder,p)
    loop = (p/'loop_matrix.f').read_text()
    den = int(re.search(r'DATA IDEN/\s*(\d+)',loop)[1])
    if 'HELAVGFACTOR/4/' not in loop or den!=(8 if name in ('ee','ann') else 4):
        raise ValueError(f"Unexpected averaging factor for {legs}")
    # On this acceptance the two charged final legs have the same
    # |cos(theta)|. The charged-elastic reactions need a Coulomb cut.
    z,w = np.polynomial.legendre.leggauss(nodes)
    cut = .8 if name in ('ee','ep') else 1.
    z,w = z*cut,w*cut
    points = [cm_momenta(legs,c) for c in z]
    np.savetxt(p/'point.dat',points,fmt='%.17g')
    with (folder/'virtual.log').open('w') as log:
        subprocess.run(['./check'],cwd=p,stdout=log,stderr=subprocess.STDOUT,check=True)
    lines = (p/'ans.dat').read_text().splitlines()
    if len(lines)!=nodes:
        raise RuntimeError(f"{legs} expected {nodes} rows, got {len(lines)}")
    data = []
    for c,weight,line in zip(z,w,lines):
        *raw,status = line.split()
        if int(status)!=120 or len(raw)!=4:
            raise RuntimeError(f"{legs} MadLoop error at z={c}: {line}")
        # Remove the final-state factorial, retaining the spin average.
        vals = [float(x)*den/4 for x in raw]
        if not all(map(math.isfinite,vals)) or vals[0]<=0:
            raise ValueError(f"{legs} invalid virtual values {line}")
        data.append([c,weight,*vals])
    out = output/(name+'.tsv')
    np.savetxt(out,data,delimiter='\t',header='cosine\tweight\tborn\tfinite\tpole\tdouble',
               comments='',fmt='%.17g')
    print(name,legs,'MadLoop nodes',nodes,'IDEN',den,flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nodes',type=int,default=16)
    parser.add_argument('--reuse',action='store_true',help='reuse these compiled checks')
    parser.add_argument('--output',type=Path,default=Path('.'),help='table directory')
    parser.add_argument('channels',nargs='*')
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    for name in args.channels or cases:
        scan(name,args.nodes,args.reuse,args.output)
