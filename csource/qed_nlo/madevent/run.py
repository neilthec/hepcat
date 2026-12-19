#!/usr/bin/env python3
"""Run fixed-order HEPCAT weights in MadEvent's survey integrator."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import time
import resource
import shutil
import subprocess
import sys
from host import generate, LEGS, INTERNAL, FOLDER
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from channels import PROCESSES as NAMES, TERM_FIELDS, options, modes, kinematics, set_matrix, term_row

ROOT=Path(__file__).resolve().parents[3]

def replace(f,a,b):
    s=f.read_text()
    if s.count(a)!=1: raise RuntimeError(f'Unexpected MadEvent template in {f}: {a}')
    f.write_text(s.replace(a,b))

def phase_grid(d):
    """A scalar slot is a label, so no resonance grid should be built for it."""
    f=d/'Source/dsample.f'
    replace(f,'events = max(events, 2*maxtries*get_maxsproc())',
            'if (use_cut.ne.0) events = max(events, 2*maxtries*get_maxsproc())')
    # Start with MadEvent's uniform grid. Its default 1/x preset for
    # each auxiliary propagator undersamples the low-mass corners.
    replace(f,'      if (flat_grid) then\n         if (itype.gt.1) then',
            '      return\n      if (flat_grid) then\n         if (itype.gt.1) then')
    f.write_text(f.read_text().replace('(i4,5e15.5)','(i4,5e23.15)'))


def uniform_massless_phase_space(d):
    """Draw the nested cluster masses with their exact massless density.

    For a parent of n daughters and one emitted particle, x=s_child/s_parent
    has density k(k+1)x^(k-1)(1-x), k=n-2. The two-body measure supplies
    1-x and the child volume supplies x^(k-1). Invert the CDF by bisection.
    MadEvent still supplies the random numbers, adaptive grid, angles,
    boosts, flux, and phase-space normalization.
    """
    f=d/'SubProcesses/genps.f'
    s=f.read_text()
    start=s.index('      do ibranch = -1,-ns_channel,-1')
    stop=s.index('      if (nt_channel .eq. 0 .and. nincoming .eq. 2)',start)
    f.write_text(s[:start]+"""c     HEPCAT single chain with massless final particles.
      if (nt_channel.ne.0.or.nincoming.ne.2.or.totmass.ne.0d0)
     &     error stop 'Invalid massless phase space'
      smax=s(-nbranch)
      do ibranch=-ns_channel,-1
         ix=-ibranch
         call sample_get_x(wgt,x(ix),ix,iconfig,0d0,1d0)
         xa2=0d0
         xb2=1d0
         do i=1,53
            t=0.5d0*(xa2+xb2)
            if (t**ix*(1d0+ix*(1d0-t)).lt.x(ix)) then
               xa2=t
            else
               xb2=t
            endif
         enddo
         if (t.le.0d0.or.t.ge.1d0) then
            jac=-5d0
            return
         endif
         jac=jac*smax/(ix*(ix+1)*t**(ix-1)*(1d0-t))
         s(ibranch)=smax*t
         m(ibranch)=sqrt(s(ibranch))
         smax=s(ibranch)
      enddo
""" + s[stop:])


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
    replace(p/'hepcat.cpp','HOST_LEGS',str(next(n for n in FOLDER if FOLDER[n]==d.name)))
    # MadEvent keeps both the signed and the absolute integrals. For a
    # sign-changing weight their second moments coincide, their means differ.
    # Keep adaptation on |w| but report the uncertainty of the signed weight.
    replace(d/'Source/dsample.f','sigma/vol/vol-non_zero*mean*mean*navg)  ! knt',
            'sigma/vol/vol-knt*rmean*rmean*navg)       ! knt')
    # Keep enough significant figures for smooth two-body distributions.
    f=d/'Source/dsample.f'
    if '3e13.5' not in f.read_text():raise ValueError('Unknown results.dat format')
    f.write_text(f.read_text().replace('3e13.5','3e23.15'))
    with (d/'Cards/me5_configuration.txt').open('a') as fp:
        fp.write('\nautomatic_html_opening = False\nrun_mode = 0\nnb_core = 1\nauto_update = 0\n')
    # A compiled phase-space worker can serve every process with this
    # multiplicity. Beam energies and the random seed vary between jobs.
    replace(d/'Source/setrun.f',"      include 'run_card.inc'","""      include 'run_card.inc'
      open(unit=897,file='../hepcat.beam',status='old')
      read(897,*) ebeam(1),ebeam(2),iseed
      close(897)""")
    # Param_card values are usually compiled by MadEvent. Reload these
    # slot masses for each private run, including the virtual slots.
    with (d/'Source/MODEL/param_read.inc').open('a') as f:
        f.write("\n      open(unit=898,file='../hepcat.masses',status='old')\n")
        for i in LEGS+INTERNAL:
            f.write(f"      read(898,*) MDL_HM{i}\n")
        f.write("      close(898)\n")
    # The native 50-event floor protects helicity and subprocess
    # sampling. The host has one scalar channel and no such sampling.
    replace(d/'Source/dsample.f','events = max(events, maxtries)',
            'if (use_cut.ne.0) events = max(events, maxtries)')
    phase_grid(d)
    # Use a fixed budget including rejected proposals. All selections
    # are applied in the provider. Counting only nonzero entries biases
    # very small pilot samples and can leave a vanishing rate running.
    replace(d/'Source/dsample.f',"""if (allow_update.and.(non_zero .ge. events .or. (kn .gt. 200*events .and.
     $        non_zero .gt. 5))) then""",
            """if (allow_update.and.kn.ge.events) then
           if (non_zero.eq.0) stop 'No nonzero events in iteration'""")
    # The native compile command normally prepares a helicity scan.
    # Our single-channel host needs only the fixed-order survey worker.
    cli=d/'bin/internal/madevent_interface.py'
    replace(cli,"self.compile(['madevent_forhel'], cwd=Pdir)",
                "self.compile(['madevent'], cwd=Pdir)")
    replace(cli,"self.ask_run_configuration(mode='parton')\n        self.run_card = banner_mod.RunCard(pjoin(self.me_dir, 'Cards', 'run_card.dat'))\n        self.configure_directory(html_opening =False)",
                "self.run_card = banner_mod.RunCard(pjoin(self.me_dir, 'Cards', 'run_card.dat'))\n        self.configure_directory(html_opening =False)")
    return p


def compile_host(d,p):
    (d/'compile.in').write_text('compile\nquit\n')
    with (d/'compile.log').open('w') as f:
        subprocess.run(['./bin/madevent','compile.in'],cwd=d,check=True,stdout=f,stderr=subprocess.STDOUT)
    if not (p/'madevent').is_file():
        raise RuntimeError(f'Could not build the survey worker. See {d}/compile.log')


def configure(d,p,args,legs,mode,seed):
    scale=args.mass
    energy,cut=kinematics(args,legs)
    masses=[0. if c=='a' else scale for c in legs]
    e1=(energy**2+masses[0]**2-masses[1]**2)/(2*energy)
    f=d/'Cards/param_card.dat'
    s=f.read_text()
    masses.extend([0.]*(len(LEGS)-len(masses)))
    for i in LEGS + INTERNAL:
        m=10.*energy if i in INTERNAL else masses[i-1]
        s,n=re.subn(rf'(?m)^(\s*{990000+i}\s+)\S+(\s+# HM{i}\s*$)',lambda r:r[1]+str(m)+r[2],s)
        if n!=1: raise ValueError('Host mass not found')
    f.write_text(s)
    if (d/'bin/internal/ufomodel').is_dir():
        shutil.copyfile(f,d/'bin/internal/ufomodel/param_card.dat')
    (p/'hepcat.masses').write_text(''.join(f'{v:.17g}\n' for v in masses+[10.*energy]*len(INTERNAL)))
    (p/'hepcat.beam').write_text(f'{e1:.17g} {energy-e1:.17g} {seed}\n')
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

def reuse_host(cache,d):
    """Keep every worker's cards and integration grid private."""
    src,=cache.glob('SubProcesses/P*_*')
    p=d/'SubProcesses'/src.name
    p.mkdir(parents=True)
    (d/'Cards').mkdir()
    for name in ('run_card.dat','param_card.dat'):
        shutil.copyfile(cache/'Cards'/name,d/'Cards'/name)
    shutil.copyfile(src/'dname.mg',p/'dname.mg')
    (p/'madevent').symlink_to(src/'madevent')
    return p


def fixed_grid(raw):
    count = int(raw.splitlines()[0].split()[5])
    # MadEvent retains the last three rows, numbered in the original survey.
    rows = [line.split() for line in raw.splitlines()[1:4]]
    if not rows or [int(r[0]) for r in rows] != list(range(max(1,count-2), count+1)):
        raise ValueError('Incomplete fixed-grid iterations')
    total = (1 << len(rows)) - 1
    value = sum(2**i * float(r[5]) for i,r in enumerate(rows))
    error = math.sqrt(sum((2**i * float(r[2]))**2 for i,r in enumerate(rows)))
    return value/total, error/total


def run(d,p,args,legs,mode,seed,stats=None):
    cfg=configure(d,p,args,legs,mode,seed)
    set_matrix(args,legs)
    if not (p/'madevent').exists():
        compile_host(d,p)
    # MadEvent ordinarily offsets the random stream by the generated
    # subprocess number. This single-process survey already chooses a
    # different seed per term. Use the same stream with or without a cache.
    if len(legs)>=7:
        (p/'iproc.dat').write_text('0\n')
    tag=NAMES[legs]+'-'+str(mode)
    virtual = mode==5 or (mode==1 and len(legs)>=7)
    if virtual:
        # Guard against empty iterations in sparsely accepted regions.
        # In the ordinary chart 4% of five-photon proposals pass the
        # default cuts, compared with about 30% for the massless chart.
        points=32
        if len(legs)>=7 and not args.massless_phase_space:
            photons=legs[2:].count('a')
            points+=8*photons*(photons-1)
    else:
        points=1000 if args.quick else 6100 if len(legs)>=7 and mode==2 else 10000
    points=(args.points or points)*(2 if mode==2 else 1)
    iterations=args.iterations or (3 if virtual else 5)
    adapt=0 if points<512 or getattr(args,'flat',False) or (len(legs)>=7 and mode==2) else 2
    # This is the input read by the native MadEvent survey worker in G1.
    # Keep signed and absolute rates, the native phase space and its grid.
    grid=p/'G1'
    if grid.exists():
        grid.rename(args.output/(tag+'-previous'))
    grid.mkdir()
    survey=f'{points} {iterations} 3\n0.00003\n{adapt}\n1\n0\n1\n'
    (grid/'input_app.txt').write_text(survey)
    log=args.output/(tag+'.log')
    before=resource.getrusage(resource.RUSAGE_CHILDREN)
    start=time.monotonic()
    with log.open('w') as f:
        worker=subprocess.run(['../madevent'],cwd=grid,input=survey,text=True,
                              stdout=f,stderr=subprocess.STDOUT)
    wall=time.monotonic()-start
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime
    logs=log.read_text(errors='replace')
    if 'No nonzero events in iteration' in logs:
        raise RuntimeError(f'{tag}: no accepted events in one iteration, increase --points. See {log}')
    if worker.returncode or not (grid/'results.dat').is_file():
        raise RuntimeError(f'{tag} failed. See {log}\n{logs[-800:]}')
    if f'HEPCAT provider {legs} mode {mode}' not in logs:
        raise RuntimeError(f'Provider missing in {grid}')
    raw=(grid/'results.dat').read_text()
    (args.output/(tag+'.dat')).write_text(cfg+raw)
    row=raw.splitlines()[0].split()
    # A fixed grid writes the uncertainty into the correlated column.
    x,err=float(row[9]),math.hypot(float(row[1]),float(row[2]))
    if not adapt:
        # A small pilot has a single fixed proposal. Pool the retained
        # independent iterations using sample counts, so a noisy estimate
        # of the variance does not change the weight of an iteration.
        x,err=fixed_grid(raw)
    if not (math.isfinite(x) and math.isfinite(err) and err>0):
        raise RuntimeError(f'{tag}: invalid estimate')
    # MadEvent's kevent counts only nonzero contributions.
    calls=int(re.search(r'HEPCAT evaluations: (\d+)',logs)[1])
    if stats is not None:
        stats.extend((cpu,wall,calls))
    print(f'{tag} {x:.11g} +/- {err:.4g} pb, {calls} points, {wall:.3f} s',flush=True)
    return x,err


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['madgraph','library','output']:
        parser.add_argument('--'+name,required=True,type=Path)
    parser.add_argument('--models',type=Path,default=ROOT/'models')
    options(parser)
    parser.add_argument('--points',type=int,help='Initial points, doubled for term 2')
    parser.add_argument('--iterations',type=int,help='3 or more. Each survey iteration doubles the points.')
    parser.add_argument('--quick',action='store_true',help='Start with 1000 points')
    parser.add_argument('--massless-phase-space',action='store_true',
                        help='Use massless phase-space density for final states containing only photons')
    parser.add_argument('--flat',action='store_true',help='Do not train the survey grid')
    parser.add_argument('--host-cache',type=Path,help='Directory from --build-only')
    parser.add_argument('--build-only',action='store_true',help='Build reusable survey workers and exit')
    parser.add_argument('--mass',type=float,default=1.)
    parser.add_argument('--roots',type=float)
    parser.add_argument('--profile',type=float,default=.5)
    parser.add_argument('--angle-cut','--cut',dest='cut',type=float,default=.8)
    parser.add_argument('--seed',type=int,default=3127)
    parser.add_argument('--inverse-alpha',type=float,default=137.035999084)
    args=parser.parse_args()
    for k in ['madgraph','library','output','models']:
        setattr(args,k,getattr(args,k).resolve())
    if args.points is not None and args.points<2 or len(set(args.process))!=len(args.process):
        parser.error('Need at least two points and distinct processes')
    if args.iterations is not None and not 3<=args.iterations<=20:
        parser.error('Expected 3 to 20 survey iterations')
    if args.massless_phase_space and any(p[2:].strip('a') for p in args.process):
        parser.error('--massless-phase-space requires only photons in the final state')
    if args.terms and len(set(args.terms))!=len(args.terms):
        parser.error('Duplicate terms')
    if not all(math.isfinite(x) and x>0 for x in
               (args.mass,args.inverse_alpha,args.roots if args.roots is not None else 1)):
        parser.error('Need positive finite mass, coupling and energy')
    if not (0 < args.profile < 1 and 0 < args.cut < 1):
        parser.error('Select a profile and angle cut between zero and one')
    if not (0 < args.seed and args.seed+10*(len(args.process)-1)+5 <= 30081**2):
        parser.error('The requested survey seeds must be in the range 1 to 30081 squared')
    if not args.library.is_file():parser.error('Build the optional hepcat_qed_nlo library first')
    if args.output.exists():parser.error('Choose a new output directory')
    if any(any(x.isspace() for x in str(p)) for p in [args.library,args.output]):
        parser.error('MadEvent requires simple paths without spaces')
    args.output.mkdir(parents=True)
    os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MAKEFLAGS='-j1')
    tasks=[(legs,mode) for legs in args.process for mode in modes(args,legs)]
    sizes={len(legs)+(mode==2):(legs,mode) for legs,mode in tasks}
    config=f'{args.madgraph}\n{args.library}\n{args.mass}\nslots={len(LEGS)}\n'
    if args.massless_phase_space:
        config+='massless-phase-space\n'
    if args.host_cache:
        args.host_cache=args.host_cache.resolve(strict=True)
        if args.build_only or (args.host_cache/'host.txt').read_text()!=config:
            parser.error('Rebuild with --build-only for this host version, MadGraph, provider, mass and phase-space option')
    else:
        generate(args.madgraph,args.output,sorted(sizes))
    hosts={}
    for n,(legs,mode) in sorted(sizes.items()):
        d=args.output/FOLDER[n]
        if args.host_cache:
            p=reuse_host(args.host_cache/FOLDER[n],d)
        else:
            if args.massless_phase_space:
                uniform_massless_phase_space(d)
            p=prepare(d,args.library)
            configure(d,p,args,legs,mode,args.seed)
            compile_host(d,p)
        hosts[n]=(d,p)
    if not args.host_cache:
        (args.output/'host.txt').write_text(config)
    if args.build_only:
        return
    if args.terms:
        with (args.output/'terms.tsv').open('w') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n')
            w.writerow(TERM_FIELDS)
            for legs,mode in tasks:
                stats=[]
                seed=args.seed+10*args.process.index(legs)+mode
                result=run(*hosts[len(legs)+(mode==2)],args,legs,mode,seed,stats)
                w.writerow(term_row(args,legs,mode,result,stats))
                f.flush()
    else:
        with (args.output/'rates.csv').open('w') as f:
            w=csv.writer(f)
            w.writerow(['process','two_body_pb','two_body_error_pb','real_pb','real_error_pb','total_pb','stat_error_pb'])
            for j,legs in enumerate(args.process):
                if len(legs)>=7 and legs.strip('a'):
                    # Separate the expensive finite interference. The first
                    # output column still contains the full Born-space rate.
                    x,e=run(*hosts[len(legs)],args,legs,4,args.seed+10*j+4)
                    v,ve=run(*hosts[len(legs)],args,legs,5,args.seed+10*j+5)
                    x,e=x+v,math.hypot(e,ve)
                else:
                    x,e=run(*hosts[len(legs)],args,legs,1,args.seed+10*j)
                real_seed=args.seed+10*j+(2 if len(legs)>=7 else 1)
                y,u=(0.,0.) if not legs.strip('a') else run(*hosts[len(legs)+1],args,legs,2,real_seed)
                w.writerow([legs,x,e,y,u,x+y,math.hypot(e,u)])
                f.flush()


if __name__=='__main__':
    main()
