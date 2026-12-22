#!/usr/bin/env python3
"""Random-angle MadLoop checks of model-1 four-fermion interference.

Run from the HEPCAT root after exporting a charged-current, four-quark,
elastic charged-lepton or neutrino exchange project with hepcat-loop.
The independent calculation uses MadLoop plus the massive on-shell shifts
in the corresponding *-madloop directories. The integrals in summary.json
are separate virtual coefficients. A cross section needs real radiation.
"""
import argparse
import csv
import importlib
import itertools
import json
import math
import os
from pathlib import Path
import random
import runpy
import shutil
import sys
import tempfile

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FAMILIES = {
    'leptonic': ('leptonic-current', 'charged_current'),
    'semileptonic': ('semileptonic-current', 'semileptonic'),
    'elastic': ('elastic-pair', 'elastic_check'),
    'exchangepair': ('exchange-pair', 'exchange'),
    'quarkpair': ('quark-pair', 'quark_pairs'),
    'quarkcurrent': ('quark-pair', 'quark_pairs'),
}
COLUMNS = 'process field energy cosine mu born ew_single ew_finite qcd_single qcd_finite'.split()
COLORS = ['color'+i+j for i,j in itertools.combinations('1234',2)]


def grid(args, data):
    energy = data['energy_GeV'] if args.energy is None else args.energy
    cut = data['abs_cos_max'] if args.cut is None else args.cut
    if not (energy > max(sum(data['masses'][:2]),sum(data['masses'][2:])) and
            math.isfinite(energy) and 0 < cut <= 1):
        raise ValueError('Closed channel, nonfinite energy or invalid angular cut')
    if args.grid:
        with args.grid.open() as stream:
            points = [(float(r['energy']),float(r['cosine'])) for r in csv.DictReader(stream)]
        if not points or any(e != energy or not abs(z)<cut for e,z in points):
            raise ValueError('Provide a grid of accepted points at the selected energy')
    else:
        if args.points < 2 or args.points%2:
            raise ValueError('Choose two random draws per stratum, i.e. an even point count')
        n = args.points//2
        rng = random.Random(args.seed)
        points = [(energy,cut*(2*(j+rng.random())/n-1)) for j in range(n) for _ in range(2)]
    if len(set(points))!=len(points):
        raise ValueError('Duplicate event')
    return points,cut


def selector(project, data):
    # The host comparison receives only integration.json. Use the same
    # physical crossing for both standalone references and host replays.
    a,b,c,d = data['legs']
    labels = {directory.replace('-','_'):kind for kind,(directory,_) in FAMILIES.items()}
    kind = labels.get(data['provider'])
    if data['provider']=='quark_pair':
        kind = 'quarkpair' if b==a.upper() else 'quarkcurrent'
    beam = b.swapcase() if kind in ('leptonic','semileptonic') else a
    field = d.lower() if kind=='leptonic' else c
    if kind is None or (kind=='exchangepair' and beam==field):
        raise ValueError('Expected a four-fermion channel with external charged legs')
    if (project/'process.tsv').is_file():
        with (project/'process.tsv').open() as stream:
            first = next(csv.DictReader(stream,delimiter='\t'))
        slots = first['selector'].split('.')
        expected = [kind,beam] if kind=='elastic' else [kind,beam,field]
        if slots[:len(expected)]!=expected:
            raise ValueError('Process and integration manifests disagree')
    return kind,beam,field


def quark_slot(ref,kind,beam,field):
    # The partner generator yields a generation string, while the
    # other slots yield pairs. Match the two fields structurally.
    matches = [(g,n) for g,names in ref.SLOTS.items()
               if (g=='charged')==(kind=='quarkcurrent') for n in names
               if any((beam,field)==(a,b) for a,b in ref.channels(n))]
    if len(matches)!=1:
        raise ValueError(f'Expected one MadLoop slot for {kind} {beam} {field}, got {matches}')
    group,name = matches[0]
    return group,name


def load_reference(project, data):
    kind,beam,field = selector(project,data)
    directory,module = FAMILIES[kind]
    sys.path.insert(0,str(HERE/(directory+'-madloop')))
    ref = importlib.import_module(module)
    inputs = ref.physical.inputs()
    m = data['model']
    expected = [inputs[k] for k in 'MW MZ MH MU_R MT MB MC MS MU MD Me MM MTA'.split()]
    actual = [m[k] for k in ('mw','mz','mh','scale')]+m['fermions']
    # All reference slots derive the strong coupling from the same card.
    from pairs import GS
    expected += [1/inputs['aEWM1'],GS**2/(4*math.pi)]
    actual += [m['alpha'],m['alpha_s']]
    if (data['widths'] or data['pdf'] or data['channel']!=beam or
            len(actual)!=len(expected) or
            any(not math.isclose(x,y,rel_tol=1e-12) for x,y in zip(actual,expected))):
        raise ValueError('The independent MadLoop cards require the reference model-1 inputs')
    if kind.startswith('quark'):
        group,name = quark_slot(ref,kind,beam,field)
        return ref,kind,beam,field,group,[name]
    if kind=='semileptonic':
        charge = 'nu' if beam.islower() else 'anti'
        names = [charge+'_QED',charge+'_QCD']
    else:
        names = ['charged' if kind=='exchangepair' else ref.NAME]
    return ref,kind,beam,field,None,names


def prepare(args, ref, kind, names):
    # These generators only write into a private MG5_aMC copy. One
    # installation of CutTools may be reused across the generated slots.
    if not any(Path.cwd().iterdir()):
        ref.decays.prepare(args.madgraph,args.native_ufo)
    elif not (Path('MG/models/FullDecays/CT_vertices.py').is_file() and args.work):
        raise ValueError('Expected an empty directory or a previous generated four-fermion work tree')
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1')
    folders = {}
    for name in names:
        if Path(name).exists():
            folder, = Path(name,'SubProcesses').glob('P*_*')
            if not (folder/('check_dual_shell' if kind.startswith('quark') else 'check_shell')).is_file():
                raise ValueError(f'Incomplete MadLoop probe in {folder}. Start in a new work directory.')
            folders[name] = folder
            continue
        if kind.startswith('quark'):
            ref.export(name)
        else:
            if kind=='semileptonic':
                charge,order = name.split('_')
                process = ref.SLOTS[charge]
            else:
                order = 'QED'
                process = {'leptonic':'ve e+ > vm mu+', 'elastic':'e- e+ > e- e+',
                           'exchangepair':'ve ve~ > e- e+'}[kind]
            ref.physical.pair.generate(name,['import model FullDecays-full',
                f'generate {process} QED=2 QCD=0 [virt={order}]'])
        folders[name] = ref.compile_probe(name)
    return folders


def quark_products(group,beam,field,point,born):
    # Independent projected tree from quark-pair-madloop. The MadLoop
    # probe checks its three coupling orders at every external spin.
    from quark_terms import projected
    a=b=c=norm=0.
    for spin in itertools.product((-1,1),repeat=4):
        terms = projected(group,beam,field,*point,spin)
        s,o = (float(x.ew+x.gg) for x in terms)
        a += -12*s*s+o*o/3
        b += -4*s*o-7*o*o/3
        c +=  4*s*o-2*o*o/3
        norm += 9*s*s+2*o*o
    if not math.isclose(norm/36,born,rel_tol=1e-9):
        raise ValueError('Independent color projection disagrees with MadLoop')
    return [v/36 for v in (a,b,c,c,b,a)]


def reference(args, data, points):
    ref,kind,beam,field,group,names = load_reference(args.project,data)
    # The same list is the default input grid of generate_log in pairs.py.
    # Replace its contents so all scan and pole checks use the new angles.
    ref.GRID[:] = points
    folders = prepare(args,ref,kind,names)
    tables = []
    for name in names:
        cfg = (name,folders[name],beam,field,1,'shell')
        table = ref.combine(group,*cfg) if group else ref.combine(*cfg)
        tables.append(table)
    for point in points:
        colors = [0.]*6
        if group:
            rows,pole_error,tree_error = tables[0][point]
            r = rows[()]
            if max(pole_error,tree_error)>1e-9:
                raise ValueError('Four-quark Born or soft projection discrepancy')
            born,ep,ef = math.fsum(r[:3]),r[3],r[5]
            qp,qf = math.fsum(r[7:19:4]),math.fsum(r[9:19:4])
            colors = quark_products(group,beam,field,point,born)
        else:
            born,ep,_,ef = tables[0][point][()][:4]
            qp=qf=0.
            if len(tables)==2:
                b,qp,_,qf = tables[1][point][()][:4]
                if not math.isclose(b,born,rel_tol=1e-10):
                    raise ValueError('Inconsistent Born values for QED and QCD')
                colors[-1] = -4*born/3
        values = [born,ep,ef,qp,qf,*colors]
        if not (born>0 and all(map(math.isfinite,values))):
            raise ValueError('Invalid MadLoop event')
        yield values


def compare(args, data, points, reference_rows):
    # Run an independent HEPCAT executable only after saving the reference.
    probe = runpy.run_path(str(HERE/'sm-four-fermion-host.py'))
    with tempfile.TemporaryDirectory(dir=args.output) as tmp:
        work = Path(tmp)
        (work/'probe.cpp').write_text(probe['PROBE'])
        (work/'inputs.hpp').write_text('#define HC_'+data['provider'].upper()+'\n'
            + ''.join(f'constexpr char hc_{k}[]="{v}";\n' for k,v in
                      zip(['key','field','last'],[data['channel'],*data['legs'][2:]])))
        (work/'CMakeLists.txt').write_text(
            'cmake_minimum_required(VERSION 3.18)\nproject(virtual_check LANGUAGES CXX)\n'
            'add_subdirectory("${HC_PROJECT}" spinas EXCLUDE_FROM_ALL)\n'
            'add_executable(probe probe.cpp)\ntarget_link_libraries(probe PRIVATE pair-core)\n')
        run = probe['run']
        deployment = ['-DCMAKE_OSX_DEPLOYMENT_TARGET='+k.partition('=')[2]
                      for k in (args.build/'CMakeCache.txt').read_text().splitlines()
                      if k.startswith('CMAKE_OSX_DEPLOYMENT_TARGET:') and k.partition('=')[2]]
        run(['cmake','-S','.','-B','build','-DCMAKE_BUILD_TYPE=Release',*deployment,
             '-DHEPCAT_BUILD='+str(args.build),'-DSPINAS_ROOT='+str(args.spinas),
             '-DHC_PROJECT='+str(args.project)],work)
        run(['cmake','--build','build','--target','probe'],work)
        out = run([work/'build/probe',ROOT/'models'],work,
                  ''.join(f'{e} {z}\n' for e,z in points))
    rows = [list(map(float,line.split()[1:])) for line in out.splitlines()
            if line.startswith('Event ')]
    if len(rows)!=len(points):
        raise ValueError('Missing SPINAS points')
    worst=0.
    with (args.output/'comparison.csv').open('w') as stream:
        writer=csv.writer(stream)
        writer.writerow(['energy','cosine','born','single','finite','max_error_over_born'])
        for point,row,ref in zip(points,rows,reference_rows):
            b,p,v,d,*colors=row
            born,ep,ef,qp,qf,*correlated=ref
            residual=max(abs(x-y) for x,y in zip([b,p,v,d,*colors],
                                                  [born,ep+qp,ef+qf,0.,*correlated]))/born
            writer.writerow([*point,b,p,v,residual])
            if len(colors)!=6 or not all(map(math.isfinite,row)) or not residual<5e-9:
                raise ValueError(f'HEPCAT event {point} has a residual / Born of {residual}')
            worst=max(worst,residual)
    return worst, [r[:3] for r in rows]


def integrals(rows,energy,cut,masses):
    def momentum_ratio(a,b):
        return math.sqrt((1-((a+b)/energy)**2)*(1-((a-b)/energy)**2))
    phase = (momentum_ratio(*masses[2:])/momentum_ratio(*masses[:2])
             *389379338/(32*math.pi*energy**2))
    def estimate(col):
        n=len(col)//2
        # Equal-width strata, two independent draws in each. Variance of
        # the two-sample mean is estimated from their squared difference.
        total=math.fsum(col)*cut/n
        error=math.sqrt(math.fsum((a-b)**2 for a,b in zip(col[::2],col[1::2])))*cut/n
        return {'coefficient_pb':total*phase,'error_pb':error*phase}
    return dict(zip(['born','single','finite'],map(estimate,zip(*rows))))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,required=True)
    p.add_argument('--build',type=Path)
    p.add_argument('--spinas',type=Path,default=ROOT.parent/'spinas')
    p.add_argument('--madgraph',type=Path,required=True)
    p.add_argument('--native-ufo',type=Path,required=True)
    p.add_argument('--work',type=Path,help='Private directory for reusable MadLoop probes')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seed',type=int,default=134)
    p.add_argument('--points',type=int,default=12)
    p.add_argument('--energy',type=float)
    p.add_argument('--cut',type=float)
    p.add_argument('--grid',type=Path,help='Optional CSV with energy and cosine in place of random draws')
    p.add_argument('--reference-only',action='store_true')
    args=p.parse_args()
    if not args.reference_only and not args.build:
        p.error('Supply --build for the SPINAS comparison')
    for name in ('project','build','spinas','madgraph','native_ufo','work','output'):
        if getattr(args,name):
            setattr(args,name,getattr(args,name).resolve())
    data=json.loads((args.project/'integration.json').read_text())
    points,cut=grid(args,data)
    args.output.mkdir(parents=True,exist_ok=False)
    work=args.work or args.output/'madloop'
    work.mkdir(parents=True,exist_ok=True)
    original=Path.cwd()
    try:
        os.chdir(work)
        ref=list(reference(args,data,points))
    finally:
        os.chdir(original)
    name=''.join(data['legs'][:2])
    daughters=''.join(data['legs'][2:])
    with (args.output/'virtual.csv').open('w') as stream:
        writer=csv.writer(stream)
        writer.writerow(COLUMNS+COLORS)
        for (e,z),row in zip(points,ref):
            writer.writerow([name,daughters,e,z,data['model']['scale'],*row])
    info=dict(legs=data['legs'],energy=points[0][0],cut=cut,points=len(points),
              seed=None if args.grid else args.seed,observable='Virtual coefficients before real subtraction')
    if not args.grid:
        signed=[[b,ep+qp,ef+qf] for b,ep,ef,qp,qf,*_ in ref]
        info['MadLoop']=integrals(signed,points[0][0],cut,data['masses'])
    if not args.reference_only:
        worst,actual=compare(args,data,points,ref)
        info['max_error_over_born']=worst
        if not args.grid:
            info['SPINAS']=integrals(actual,points[0][0],cut,data['masses'])
    summary=json.dumps(info,indent=2,allow_nan=False)
    (args.output/'summary.json').write_text(summary+'\n')
    if not args.work:
        # This scratch tree was created inside the fresh output directory.
        # Leave interrupted probes for diagnosis and explicit --work caches intact.
        shutil.rmtree(work)
    print(summary)


if __name__=='__main__':
    main()
