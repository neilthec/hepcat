#!/usr/bin/env python3
"""Test the SPINAS virtual callback and integrate the gg -> gg coefficient.

python3 tests/checks/sm-gluon-jets.py --build tests/results/sm-ir
Add --full to check the three-angle grid in 31 channels. Add
--madgraph PATH --ufo PATH to generate a separate MadLoop integration
and MadGraph real emission in fresh scratch. These are independent
matrix elements with the same two-cutoff subtraction, not MadFKS.
"""
import argparse
import csv
from pathlib import Path
import math
import re
import statistics
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ELASTIC = HERE/'gluon-elastic-madloop'
ENERGY = 500.
CUT = .8
G = 1.117


def run(cmd, cwd, **kwargs):
    return subprocess.run(cmd, cwd=cwd, check=True, text=True, **kwargs)


def compile_probe(args, folder, mode):
    legs = ['G','G','G','G'] if mode == 'FOUR_GLUON' else ['G','G','t','T']
    run([args.build/'hepcat-loop', ROOT/'models', *legs, '--spinas', folder], ROOT)
    with (folder/'CMakeLists.txt').open('a') as out:
        out.write(f"""
add_executable(probe "{HERE}/sm-gluon-jets.cpp")
target_include_directories(probe PRIVATE "{ROOT}/csource/sm_loop_hosts/particle")
target_compile_definitions(probe PRIVATE HC_{mode})
target_link_libraries(probe PRIVATE pair-core)
""")
    deployment = []
    for setting in (args.build/'CMakeCache.txt').read_text().splitlines():
        if setting.startswith('CMAKE_OSX_DEPLOYMENT_TARGET:') and setting.partition('=')[2]:
            deployment.append('-DCMAKE_OSX_DEPLOYMENT_TARGET=' + setting.partition('=')[2])
    run(['cmake','-S',folder,'-B',folder/'build','-DCMAKE_BUILD_TYPE=Release',
         f'-DHEPCAT_BUILD={args.build}',f'-DSPINAS_ROOT={args.spinas}',*deployment], ROOT)
    run(['cmake','--build',folder/'build','--target','probe'], ROOT)
    return folder/'build/probe'


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def grid(virtual, full):
    sources = [('qcd-', HERE/'gluon-quark-madloop'/'qcd-averaged.csv'),
               ('ew-', HERE/'gluon-quark-madloop'/'ew-averaged.csv')] if virtual else [
               ('qcd-', ELASTIC/'averaged.csv')]
    data = {}
    for sector, source in sources:
        for item in rows(source):
            if not full and float(item['energy']) != ENERGY:
                continue
            key = (item.get('process','GGGG'),item.get('field','G'))
            point = tuple(item[x] for x in ('energy','cosine','mu'))
            record = data.setdefault(key,{}).setdefault(point,{})
            if sector in record:
                raise ValueError(f'Duplicate {key} {point} in {source}')
            record[sector] = item
    if len(data) != (30 if virtual else 1) or any(len(d) != (3 if full else 1) for d in data.values()):
        raise ValueError('Incomplete MadLoop grid')
    for k, d in data.items():
        if not all(len(x) == len(sources) for x in d.values()):
            raise ValueError(f'Missing amplitude for {k}')
    return data


def check(exe, key, points):
    lines = ''.join(' '.join(coords)+'\n' for coords in points)
    proc = run([exe,ROOT/'models',*key], ROOT, input=lines, capture_output=True)
    values = [list(map(float,s.split()[1:])) for s in proc.stdout.splitlines() if s.startswith('Virtual ')]
    if len(values) != len(points):
        raise ValueError('Incomplete SPINAS run')
    peak = 0.
    for (p, r), v in zip(points.items(), values):
        born = float(r['qcd-']['born'])
        if not (born > 0 and math.isclose(born, float(r.get('ew-',r['qcd-'])['born']),rel_tol=1.e-9)):
            raise ValueError('Inconsistent Born terms')
        ref = [born]+[float(r.get(s,{}).get(k,0)) for s in ('ew-','qcd-') for k in ('ir2_re','ir_re','re')]
        if len(v) != len(ref):
            raise ValueError('Incomplete virtual coefficients')
        for x, y in zip(v,ref):
            diff = abs(x-y)/born
            if not diff <= 2.e-8:
                raise ValueError(f'{key} {p}: expected {y}, got {x}')
            peak = max(peak,diff)
    print(*key, 'events', len(points), 'max error/B', peak, flush=True)
    results = [list(map(float,s.split()[1:])) for s in proc.stderr.splitlines() if s.startswith('Slicing ')]
    return values,results


def native(args, work):
    run([sys.executable,'-B',ELASTIC/'integrate.py',args.madgraph,args.ufo], work)
    return rows(work/'averaged.csv'),native_real(work,args.draws)


def native_real(work, draws):
    # The virtual validator has already made a private working copy of MG.
    (work/'generate.mg5').write_text("""set automatic_html_opening False
set auto_update 0
set nb_core 1
import model sm
generate g g > g g g QCD=3
output standalone five
quit
""")
    run(['MG/bin/mg5_aMC','generate.mg5'], work)
    five, = (work/'five/SubProcesses').glob('P*_*')
    if not re.search(r'DATA IDEN/\s*1536/', (five/'matrix.f').read_text()):
        raise ValueError('Unexpected five-gluon symmetry or averaging')
    path = work/'five/Cards/param_card.dat'
    card,n = re.subn(r'( +3 +)\S+( +# aS )', lambda m:m[1]+repr(G*G/(4*math.pi))+m[2],
                     path.read_text())
    if n != 1:
        raise ValueError('Unexpected strong input')
    path.write_text(card)
    (five/'independent.f90').write_text("""subroutine init() bind(C)
  call setpara('param_card.dat')
end subroutine
subroutine real5g(p,answer) bind(C)
  use, intrinsic :: iso_c_binding
  real(c_double) p(0:3,5),answer
  call smatrix(p,answer)
end subroutine
""")
    run(['make','check'], five)
    run(['gfortran','-O3','-fPIC','-c','independent.f90'],five)
    run(['gfortran','-shared','-o','standalone.so','independent.o','matrix.o',
         '-L../../lib','-ldhelas','-lmodel'],five)
    cmd = ['c++','-O3','-std=c++17','-I'+str(ROOT/'csource/sm_loop_hosts/particle'),ELASTIC/'real.cpp','-o','real']
    if sys.platform.startswith('linux'):
        cmd.append('-ldl')
    run(cmd, five)
    r = run(['./real','./standalone.so',str(ENERGY),str(CUT),str(draws),'16473',str(G)],five,capture_output=True)
    print(r.stdout.strip())
    return tuple(map(float,r.stdout.splitlines()[-1].split()[-2:]))


def integrate(exe, samples, hard):
    points = {tuple(x[k] for k in ('energy','cosine','mu')):{'qcd-':x} for x in samples}
    if len(points)!=len(samples) or len(points)<4:
        raise ValueError('Invalid MadLoop sample')
    values,[(mean,ct,h0,err0,_)] = check(exe, ('GGGG','G'), points)
    norm = CUT*.389379e9/(32*math.pi*ENERGY**2)
    for native_,(label,(h,err)) in enumerate([('SPINAS',(h0,err0)),('MadLoop + MG',hard)]):
        # Same stratified virtual angles, two independent real samples.
        # The unstratified spread conservatively estimates the MC error.
        virt = []
        for x,v in zip(samples,values):
            z = float(x['cosine'])
            value = float(x['re']) if native_ else v[6]
            virt.append(value*(1-z)**2/(1-CUT))
        cross = (mean + statistics.mean(virt) + ct + h)*norm
        sigma = math.hypot(err,statistics.stdev(virt)/math.sqrt(len(virt)))*norm
        print(label, 'signed gg coefficient',cross,'+/-',sigma,'pb')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--build',type=Path,required=True)
    p.add_argument('--spinas',type=Path,default=ROOT.parent/'spinas')
    p.add_argument('--full',action='store_true')
    p.add_argument('--madgraph',type=Path)
    p.add_argument('--ufo',type=Path)
    p.add_argument('--draws',type=int,default=1048576)
    args = p.parse_args()
    args.build = args.build.resolve()
    args.spinas = args.spinas.resolve()
    if bool(args.madgraph) != bool(args.ufo):
        p.error("Supply both MadGraph and the massive UFO")
    with tempfile.TemporaryDirectory(dir=args.build) as tmp:
        root = Path(tmp)
        for kind in ['GLUON_QUARK','FOUR_GLUON']:
            probe = compile_probe(args,root/kind,kind)
            for key,points in grid(kind=='GLUON_QUARK',args.full).items():
                check(probe,key,points)
        if args.madgraph:
            ref = root/'reference'
            ref.mkdir()
            integrate(probe,*native(args,ref))
