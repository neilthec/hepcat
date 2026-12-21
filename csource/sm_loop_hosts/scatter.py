#!/usr/bin/env python3
"""Build numerical hosts for gluon fusion to two SM bosons."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil

from run import (DEFAULTS, HERE, ROOT, SCATTER, compile_calchep, compile_madevent,
                 generate, replace_once, run, set_masses)

SOURCE = HERE / 'scattering'
FLAVORS = ['mt', 'mb', 'mc', 'ms', 'mu', 'md']


def final_masses(args):
    masses = {'a':0., 'w+':args.mw, 'w-':args.mw, 'z':args.mz, 'h':args.mh}
    return tuple(masses[x] for x in SCATTER[args.process].split())


def config(args, folder):
    """Compile one parameter point. The loop still runs at each accepted momentum."""
    masses = ','.join(str(getattr(args, key)) for key in FLAVORS)
    m3, m4 = final_masses(args)
    left, right = SCATTER[args.process].split()
    (folder/'inputs.h').write_text(f"""
#define HC_{args.process.upper()} 1
static const double hc_m3={m3}, hc_m4={m4};
static const int hc_identical={int(left == right)};
static const double hc_mh={args.mh};
static const double hc_mz={args.mz}, hc_mw={args.mw}, hc_roots={args.roots};
static const char* const hc_models={json.dumps(str(args.models))};
static const double hc_masses[6]={{{masses}}};
static const double hc_alpha={args.alpha}, hc_alpha_s={args.alpha_s};
static const double hc_cut={args.cut};
""")


def calchep(args, *, configure=config, source=SOURCE, momentum=None):
    folder = args.output / ('ch-' + args.process)
    for name in ('models', 'tmp', 'so_generated', 'results'):
        (folder/'aux'/name).mkdir(parents=True)
    configure(args, folder)
    beam = args.roots / 2 if momentum is None else momentum
    state = f'inP1={beam:.17g} inP2={beam:.17g} inPD=0'
    (folder/'aux/session.dat').write_text(
        f'#Initial_state\n {state}\n Polarizations= {{ 0 0 }}\n'
        ' StrFun1="OFF"\n StrFun2="OFF"\n#Parallelization   0\n#END\n')
    compile_calchep(args, folder, source, [args.provider, f'-Wl,-rpath,{args.provider.parent}'])
    session = folder/'session.dat'
    text = session.read_text()
    for key,value in (('Vegas_calls', f'1x1 {args.points}x{args.iterations}'),
                      ('Initial_state', state), ('Random',f'{args.seed:08X}330E')):
        text, n = re.subn('(?m)^#'+key+' .*$', '#'+key+' '+value, text)
        if n != 1:
            raise RuntimeError(f'Missing {key} in session.dat')
    session.write_text(text)
    run(['./n_calchep', '-blind', '[[[[[[[[[{[[[[[[{0'], folder, 'freeze.log')
    session.write_text(re.sub(r'(?m)^#Initial_state .*$', '#Initial_state  '+state, session.read_text()))
    run(['./n_calchep', '-blind', '[[[[[[[[[{[[[{0'], folder, 'vegas.log')
    row = next(line for line in session.read_text().splitlines() if line.startswith('#Vegas_integral '))
    var, total, _, n, frozen, count, *_ = map(float, row.split()[1:])
    if n != args.iterations or frozen != 1 or count <= 0 or var < 0:
        raise RuntimeError(f'Incomplete VEGAS run in {folder}')
    return total/n, math.sqrt(var)/n, int(count)


def madevent(args, *, configure=config, source=SOURCE, beams=None):
    if beams is None:
        generate(args, scattering=True)
    folder = args.output / ('me-' + args.process)
    matrix, = folder.glob('SubProcesses/P*/matrix.f')
    p = matrix.parent
    s = matrix.read_text()
    states = {'z':3, 'w':3, 'g':2, 'a':2, 'h':1}
    ncomb = math.prod(states[x] for x in args.process) if beams is None else 1
    if 'NDIAGS=1)' not in s or 'NGRAPHS=1)' not in s or f'NCOMB={ncomb})' not in s:
        raise RuntimeError(f'Unexpected number of channels or helicities in {matrix}')
    # Replace SMATRIX itself. The provider already sums physical helicities
    # and colors and averages the incident gluons. event_weight includes final symmetry.
    matrix.write_text(s[:s.index('C     BEGIN CODE')] + """C     HEPCAT unpolarized integration only
      CALL HC_WEIGHT(P,ANS)
      NTRY=NTRY+1
      GOODHEL(1)=.TRUE.
      SELECTED_HEL=1
      SELECTED_COL=1
      AMP2(1)=ANS
      JAMP2(0)=1
      JAMP2(1)=ANS
      END
""")
    configure(args, p)
    shutil.copyfile(SOURCE/'madevent.c', p/'madevent.c')
    shutil.copyfile(source/'weight.h', p/'weight.h')
    mk = folder/'SubProcesses/makefile'
    replace_once(mk,'$(PROG): $(PROCESS)','$(PROG): hepcat.o $(PROCESS)')
    replace_once(mk,'$(FC) -o $(PROG) $(PROCESS)','$(FC) -o $(PROG) hepcat.o $(PROCESS)')
    replace_once(mk,'$(BIASDEPENDENCIES) -fopenmp\n\n$(PROG)_forhel',
                 f'$(BIASDEPENDENCIES) -fopenmp "{args.provider}" "-Wl,-rpath,{args.provider.parent}"\n\n$(PROG)_forhel')
    with mk.open('a') as f:
        f.write('\nhepcat.o: madevent.c weight.h inputs.h\n\tcc -std=c99 -O2 -c $< -o $@\n')
    card = folder/'Cards/run_card.dat'
    text = card.read_text()
    settings = dict(lpp1=0, lpp2=0, ebeam1=args.roots/2, ebeam2=args.roots/2,
                    pta=0, etaa=-1, draa=0, nhel=0, iseed=args.seed, use_syst=False,
                    fixed_ren_scale=True, fixed_fac_scale=True, scale=args.roots)
    if beams is not None:
        settings.update(ebeam1=beams[0], ebeam2=beams[1], scale=args.scale)
        for key in ('pta', 'etaa', 'draa'):
            del settings[key]
    elif args.process != 'ggaa':
        del settings['draa']
        name = 'm'+args.process[2]
        set_masses(folder, **{name:getattr(args,name)})
    if beams is None and 'a' not in args.process:
        del settings['pta'], settings['etaa']
    if 'fixed_fac_scale1' in text and 'fixed_fac_scale2' in text:
        settings.update(fixed_fac_scale1=True, fixed_fac_scale2=True)
        del settings['fixed_fac_scale']
    for key,value in settings.items():
        text,n = re.subn(r'(?im)^[ \t]*\S+([ \t]*=[ \t]*'+key+r'\s)',
                         lambda r:'  '+str(value)+r[1],text)
        if n != 1:
            raise RuntimeError(f'Missing {key} in run_card.dat')
    card.write_text(text)
    # A complete spin and color sum per call needs no helicity training.
    # Set a fixed number of proposals even when the angular cut rejects some.
    f = folder/'Source/dsample.f'
    replace_once(f,'events = max(events, maxtries)',
                 'if (use_cut.ne.0) events = max(events, maxtries)')
    replace_once(f,'events = max(events, 2*maxtries*get_maxsproc())',
                 'if (use_cut.ne.0) events = max(events, 2*maxtries*get_maxsproc())')
    replace_once(f,'      if (flat_grid) then\n         if (itype.gt.1) then',
                 '      return\n      if (flat_grid) then\n         if (itype.gt.1) then')
    replace_once(f, """if (allow_update.and.(non_zero .ge. events .or. (kn .gt. 200*events .and.
     $        non_zero .gt. 5))) then""",
                 """if (allow_update.and.kn.ge.events) then
           if (non_zero.eq.0) stop 'No nonzero points in iteration'""")
    # The direct worker reads its base seed from a common block. The
    # run_card parameter by itself is only applied during a full launch.
    replace_once(folder/'Source/setrun.f', "      include 'run_card.inc'",
                 f"      include 'run_card.inc'\n      iseed={args.seed}")
    compile_madevent(folder, p)
    grid = p/'G1'
    grid.mkdir()
    survey = f'{args.points} {args.iterations} 3\n0.0000001\n0\n1\n0\n1\n'
    (grid/'input_app.txt').write_text(survey)
    run(['../madevent'], grid, 'survey.log', input=survey)
    row = (grid/'results.dat').read_text().splitlines()[0].split()
    value, error, count, iterations = float(row[9]), float(row[2]), int(row[3]), int(row[5])
    if count <= 0 or iterations < 3:
        raise RuntimeError(f'Incomplete survey in {grid}')
    return value, error, count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--provider', type=Path, required=True)
    parser.add_argument('--models', type=Path, default=ROOT/'models')
    parser.add_argument('--calchep', type=Path)
    parser.add_argument('--madgraph', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--points', type=int, default=200)
    parser.add_argument('--iterations', type=int, default=4)
    parser.add_argument('--seed', type=int, default=8411)
    parser.add_argument('--process', choices=SCATTER, default='ggaa')
    parser.add_argument('--mh', type=float, default=DEFAULTS['mh'])
    parser.add_argument('--mz', type=float, default=DEFAULTS['mz'])
    parser.add_argument('--mw', type=float, default=DEFAULTS['mw'])
    parser.add_argument('--roots', type=float, help='CM energy in GeV (100 for ggaa, 400 for gghh, otherwise 250)')
    parser.add_argument('--cut', type=float, default=.8)
    parser.add_argument('--alpha', type=float, default=DEFAULTS['alpha'])
    parser.add_argument('--alpha_s', type=float, default=DEFAULTS['alpha_s'])
    for k,m in zip(FLAVORS,[173.,4.7,3.5,2.5,1.5,1.]):
        parser.add_argument('--'+k, type=float, default=m)
    args = parser.parse_args()
    if args.roots is None:
        args.roots = {'ggaa':100., 'gghh':400.}.get(args.process,250.)
    if not 0 < args.mw < args.mz or args.roots <= sum(final_masses(args)):
        parser.error('Expected MW < MZ and a CM energy above threshold')
    if args.process in ('ggzz','ggww','gghh') and args.roots == args.mh:
        parser.error('The stable Higgs pole is singular')
    if not (args.calchep or args.madgraph):
        parser.error('Provide --calchep and/or --madgraph')
    if not 0 < args.cut < 1 or not 0 < args.seed < 30081 or args.points < 20 or args.iterations < 3:
        parser.error('Expected a cut in (0,1), seed 1..30080, at least 20 points and 3 iterations.')
    for key in ['roots','alpha','alpha_s','mw','mz','mh',*FLAVORS]:
        v = getattr(args,key)
        if not math.isfinite(v) or v < 0 or (v == 0 and key not in FLAVORS):
            parser.error('Invalid input '+key)
    for key in ('provider','models','calchep','madgraph'):
        if getattr(args,key):
            setattr(args, key, getattr(args,key).resolve(strict=True))
    args.output = args.output.resolve()
    args.output.mkdir(parents=True,exist_ok=False)
    (args.output/'inputs.json').write_text(json.dumps(vars(args),indent=2,default=str)+'\n')
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    with (args.output/'rates.tsv').open('w') as out:
        writer = csv.writer(out, delimiter='\t',lineterminator='\n')
        writer.writerow(['host','rate_pb','error_pb','host_count'])
        for name, runner, label in [('calchep',calchep,'n_calchep'),('madgraph',madevent,'MadEvent')]:
            if not getattr(args,name):
                continue
            rate, err, count = runner(args)
            if not math.isfinite(rate) or not math.isfinite(err) or rate <= 0. or err < 0.:
                raise RuntimeError('Invalid integral in '+label)
            print(f'{label:12} {rate:.10g} +/- {err:.4g} pb', flush=True)
            writer.writerow([label,rate,err,count])
            out.flush()


if __name__ == '__main__':
    main()
