#!/usr/bin/env python3
"""Run fixed-order HEPCAT weights in MadEvent's survey integrator."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from host import generate

ROOT=Path(__file__).resolve().parents[3]
NAMES={'aaeE':'pair-production','eEaa':'annihilation','eaea':'compton',
       'eeee':'moller','eEeE':'bhabha','aaaa':'light-by-light'}

def replace(f,a,b):
    s=f.read_text()
    if s.count(a)!=1: raise RuntimeError(f'Unexpected MadEvent template in {f}: {a}')
    f.write_text(s.replace(a,b))

def prepare(d,lib):
    """Remove the host matrix element and install the spin-averaged callback."""
    p,=d.glob('SubProcesses/P*_*')
    f=p/'matrix.f'
    s=f.read_text()
    if 'NGRAPHS=1)' not in s or 'NDIAGS=1)' not in s:
        raise RuntimeError('Expected one phase-space channel')
    # The first SMATRIX is the only entry used in this single-channel survey.
    # Drop every helper that evaluates the placeholder scalar coupling.
    s=s[:s.index('C     BEGIN CODE')]+"""      CALL HC_WEIGHT(P,ANS)
      NTRY=NTRY+1
      GOODHEL(1)=.TRUE.
      SELECTED_HEL=1
      SELECTED_COL=1
      AMP2(1)=DABS(ANS)
      JAMP2(0)=1
      JAMP2(1)=DABS(ANS)
      END
"""
    f.write_text(s)
    mk=d/'SubProcesses/makefile'
    replace(mk,'$(PROG): $(PROCESS)','$(PROG): hepcat.o $(PROCESS)')
    replace(mk,'$(FC) -o $(PROG) $(PROCESS)','$(FC) -o $(PROG) hepcat.o $(PROCESS)')
    replace(mk,'$(BIASDEPENDENCIES) -fopenmp\n\n$(PROG)_forhel',
            f'$(BIASDEPENDENCIES) -fopenmp {lib} -Wl,-rpath,{lib.parent}\n\n$(PROG)_forhel')
    with mk.open('a') as fp:
        fp.write('\nhepcat.o: hepcat.cpp\n\tc++ -std=c++17 -O2 -c $< -o $@\n')
    shutil.copyfile(Path(__file__).with_name('callback.cpp'),p/'hepcat.cpp')
    replace(p/'hepcat.cpp','HOST_TERM','1' if d.name=='two' else '2')
    # MadEvent keeps both the signed and the absolute integrals. For a
    # sign-changing weight their second moments coincide, their means differ.
    # Keep adaptation on |w| but report the uncertainty of the signed weight.
    replace(d/'Source/dsample.f','sigma/vol/vol-non_zero*mean*mean*navg)  ! knt',
            'sigma/vol/vol-non_zero*rmean*rmean*navg)  ! knt')
    # Keep enough significant figures for smooth two-body distributions.
    f=d/'Source/dsample.f'
    if '3e13.5' not in f.read_text():raise ValueError('Unknown results.dat format')
    f.write_text(f.read_text().replace('3e13.5','3e23.15'))
    with (d/'Cards/me5_configuration.txt').open('a') as fp:
        fp.write('\nautomatic_html_opening = False\nrun_mode = 0\nnb_core = 1\nauto_update = 0\n')
    return p

def configure(d,p,args,legs,mode,seed):
    scale=args.mass
    energy=args.roots or (scale if legs=='aaaa' else 2.5*scale)
    cut=args.cut if legs.lower()=='eeee' else 1.
    masses=[0. if c=='a' else scale for c in legs]
    e1=(energy**2+masses[0]**2-masses[1]**2)/(2*energy)
    f=d/'Cards/param_card.dat'
    s=f.read_text()
    for i,m in enumerate(masses+[0,0,10*energy],1):
        if i in (5,6):continue
        s,n=re.subn(rf'(?m)^(\s*99000{i}\s+)\S+(\s+# HM{i}\s*$)',lambda r:r[1]+str(m)+r[2],s)
        if n!=1: raise ValueError('Host mass not found')
    f.write_text(s)
    shutil.copyfile(f,d/'bin/internal/ufomodel/param_card.dat')
    f=d/'Cards/run_card.dat'
    s=f.read_text()
    for k,v in dict(lpp1=0,lpp2=0,ebeam1=e1,ebeam2=energy-e1,iseed=seed,
                    nevents=100,nhel=0,use_syst=False,fixed_ren_scale=True,
                    fixed_fac_scale1=True,fixed_fac_scale2=True,scale=scale).items():
        s,n=re.subn(r'(?im)^[ \t]*\S+([ \t]*=[ \t]*'+k+r'\s)',lambda r:'  '+str(v)+r[1],s)
        if n!=1: raise ValueError(f'Host setting {k} not found')
    f.write_text(s)
    config=f'{args.models}\n{legs} {mode} {scale} {energy} {args.inverse_alpha} {cut} {args.profile}\n'
    (p/'hepcat.in').write_text(config)
    return config

def run(d,p,args,legs,mode,seed):
    cfg=configure(d,p,args,legs,mode,seed)
    tag=NAMES[legs]+'-'+str(mode)
    log=args.output/(tag+'.log')
    points=args.points if mode==1 else 2*args.points
    # Use a fresh grid for each channel to avoid continuation from another process.
    grid=p/'G1'
    if grid.exists():grid.rename(args.output/(tag+'-previous'))
    (d/'survey.in').write_text(f'survey run_{seed} --points={points} --iterations=5 --accuracy=0.00003 -f\nquit\n')
    with log.open('w') as f:
        subprocess.run(['./bin/madevent','survey.in'],cwd=d,check=True,stdout=f,stderr=subprocess.STDOUT)
    if 'End survey' not in log.read_text() or not (grid/'results.dat').is_file():
        raise RuntimeError(f'{tag} failed. See {log} and {grid}/run1_app.log')
    logs=(grid/'run1_app.log').read_text()
    if 'HEPCAT '+legs+':' not in logs:raise RuntimeError(f'Provider missing in {grid}')
    raw=(grid/'results.dat').read_text()
    (args.output/(tag+'.dat')).write_text(cfg+raw)
    row=raw.splitlines()[0].split()
    x,err=float(row[9]),float(row[1])
    if not (math.isfinite(x) and math.isfinite(err) and err>0):
        raise RuntimeError(f'{tag}: invalid estimate')
    print(tag,x,'+/-',err,'pb',flush=True)
    return x,err

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['madgraph','library','output']:
        parser.add_argument('--'+name,required=True,type=Path)
    parser.add_argument('--models',type=Path,default=ROOT/'models')
    parser.add_argument('--points',type=int,default=10000)
    parser.add_argument('--process',choices=NAMES,nargs='+',default=list(NAMES))
    parser.add_argument('--mass',type=float,default=1.)
    parser.add_argument('--roots',type=float)
    parser.add_argument('--profile',type=float,default=.5)
    parser.add_argument('--angle-cut','--cut',dest='cut',type=float,default=.8)
    parser.add_argument('--seed',type=int,default=3127)
    parser.add_argument('--inverse-alpha',type=float,default=137.035999084)
    args=parser.parse_args()
    for k in ['madgraph','library','output','models']:
        setattr(args,k,getattr(args,k).resolve())
    if args.points<1 or len(set(args.process))!=len(args.process):
        parser.error('Need positive statistics and distinct processes')
    if not all(math.isfinite(x) and x>0 for x in
               (args.mass,args.inverse_alpha,args.roots if args.roots is not None else 1)):
        parser.error('Need positive finite mass, coupling and energy')
    if not (0 < args.profile < 1 and 0 < args.cut < 1):
        parser.error('Select a profile and angle cut between zero and one')
    if not (0 < args.seed and args.seed+10*(len(args.process)-1)+1 <= 30081**2):
        parser.error('The requested survey seeds must be in the range 1 to 30081 squared')
    if not args.library.is_file():parser.error('Build the optional hepcat_qed_nlo library first')
    if args.output.exists():parser.error('Choose a new output directory')
    if any(any(x.isspace() for x in str(p)) for p in [args.library,args.output]):
        parser.error('MadEvent requires simple paths without spaces')
    args.output.mkdir(parents=True)
    os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MAKEFLAGS='-j1')
    generate(args.madgraph,args.output)
    hosts={}
    for i in (1,2):
        d=args.output/('two' if i==1 else 'three')
        hosts[i]=(d,prepare(d,args.library))
    with (args.output/'rates.csv').open('w') as f:
        w=csv.writer(f)
        w.writerow(['process','two_body_pb','two_body_error_pb','real_pb','real_error_pb','total_pb','stat_error_pb'])
        for j,legs in enumerate(args.process):
            x,e=run(*hosts[1],args,legs,1,args.seed+10*j)
            y,u=(0.,0.) if legs=='aaaa' else run(*hosts[2],args,legs,2,args.seed+1+10*j)
            w.writerow([legs,x,e,y,u,x+y,math.hypot(e,u)])
            f.flush()
if __name__=='__main__':main()
