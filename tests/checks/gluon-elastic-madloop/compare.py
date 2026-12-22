#!/usr/bin/env python3
"""Check a signed four-gluon NLO host integral with MadLoop and MadGraph.

Generate all matrix elements in isolated MG5 scratch. Use the same jet
measurement, MSbar convention and slicing terms as the two numerical hosts.
Use additional independent samples for the hard three-gluon integral.
"""
import argparse
import csv
import ctypes
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def check_inputs(data):
    if (data['provider'] != 'four_gluon' or data['legs'] != ['G']*4 or
            data['masses'] != [0]*4 or data['widths'] or data['pdf'] or
            data['radiation'] != 'gluon jets'):
        raise ValueError('Need the gluon jet host inputs without widths or PDFs')
    m = data['model']
    actual = [m['scale'], math.sqrt(4*math.pi*m['alpha_s']), *m['fermions'][:6]]
    standard = [91.29214308315318, 1.117, 172.5, 4.2, 1.3, .095, .00216, .0047]
    if len(actual) != len(standard) or not all(math.isclose(x,y,rel_tol=1.e-12)
                                             for x,y in zip(actual,standard)):
        raise ValueError('MadLoop validation expects the model-1 masses, coupling and scale')
    if not (0 < data['abs_cos_max'] < 1 and data['energy_GeV']>0 and
            data['jet_draws']>=16 and data['jet_draws']%16==0):
        raise ValueError('Invalid acceptance, beam energy or real sample size')
    second, count = data.get('second_jet_fraction',1.), data.get('count_jets',False)
    if not (type(count) is bool and .5 <= second <= 1 and (not count or second == 1)):
        raise ValueError('Invalid or conflicting jet cuts')


def invoke(cmd, cwd, output):
    env = dict(os.environ, MAKEFLAGS='-j1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    # Let the Python driver import the installed dependencies first. It
    # creates the private HOME itself before the first MG subprocess.
    home = output.parent/'work/home'
    if home.is_dir():
        env['HOME'] = str(home)
    with output.open('a') as f:
        subprocess.run(cmd,cwd=cwd,stdout=f,stderr=subprocess.STDOUT,check=True,env=env)


def generate_real(work, data, seed):
    log = work.parent/'real.log'
    # No quark mass enters this pure-gluon tree. Override alpha_s.
    (work/'generate.mg5').write_text("""set automatic_html_opening False
set auto_update 0
set nb_core 1
import model sm
generate g g > g g g QCD=3
output standalone five
quit
""")
    invoke(['MG/bin/mg5_aMC','generate.mg5'],work,log)
    folder, = (work/'five/SubProcesses').glob('P*_*')
    if not re.search(r'DATA IDEN/\s*1536/',(folder/'matrix.f').read_text()):
        raise ValueError('Unexpected MadGraph initial average or 3! factor')
    card = work/'five/Cards/param_card.dat'
    g = 1.117
    text,count = re.subn(r'( +3 +)\S+( +# aS )',lambda m:m[1]+repr(g*g/(4*math.pi))+m[2],
                         card.read_text())
    if count!=1:
        raise ValueError('MadGraph card lacks a unique strong coupling')
    card.write_text(text)
    (folder/'independent.f90').write_text("""subroutine init() bind(C)
  call setpara('param_card.dat')
end subroutine
subroutine real5g(p,answer) bind(C)
  use, intrinsic :: iso_c_binding
  real(c_double) p(0:3,5),answer
  call smatrix(p,answer)
end subroutine
""")
    invoke(['make','check'],folder,log)
    invoke(['gfortran','-O3','-fPIC','-c','independent.f90'],folder,log)
    invoke(['gfortran','-shared','-o','standalone.so','independent.o','matrix.o',
            '-L../../lib','-ldhelas','-lmodel'],folder,log)
    cmd = ['c++','-O3','-std=c++17','-I'+str(ROOT/'csource/sm_loop_hosts/particle'),
           HERE/'real.cpp','-o','real']
    if sys.platform.startswith('linux'):
        cmd.append('-ldl')
    invoke(cmd,folder,log)
    args = [data['energy_GeV'],data['abs_cos_max'],data['jet_draws'],seed,g,
            data['soft_slicing'],data['collinear_slicing'],data['jet_radius'],data['model']['scale'],
            data.get('second_jet_fraction',1.),int(data.get('count_jets',False))]
    invoke(['./real','./standalone.so',*map(str,args)],folder,log)
    lines = log.read_text().splitlines()
    integrated, = [l.split() for l in lines if l.startswith('Integrated ')]
    matrix, = [l.split() for l in lines if l.startswith('MadGraph ')]
    return dict(born=float(integrated[1]),unresolved=float(integrated[2]),
                accepted=int(matrix[1]),max_real_relative=float(matrix[2]),
                hard=float(matrix[3]),error=float(matrix[4]),seed=seed)


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def paired_estimate(values):
    """Mean and sampling error for two independent draws per equal-width stratum."""
    n = len(values)
    if n < 2 or n % 2 or not all(map(math.isfinite,values)):
        raise ValueError('Expected complete pairs of finite virtual weights')
    # Each difference squared estimates twice the variance in that stratum.
    # The integral uses a weight of 1/n for each draw. Variation between
    # strata contributes to the mean, but is not sampling noise.
    variance = math.fsum((a-b)**2 for a,b in zip(values[::2],values[1::2]))/(n*n)
    return math.fsum(values)/n, math.sqrt(variance)


def compare_angles(inputs, data, target, count):
    path = Path((inputs.parent/'provider/build/location').read_text().strip()).resolve(strict=True)
    if not path.is_relative_to(inputs.parent):
        raise ValueError('Use the local, exported host provider for this integration')
    library = ctypes.CDLL(str(path))
    callback = library.hc_gluon_virtual
    callback.argtypes = [ctypes.c_double,ctypes.POINTER(ctypes.c_double)]
    callback.restype = ctypes.c_int
    grid = rows(target/'averaged.csv')
    checks = rows(target/'checks.csv')
    if len(checks)!=count or len({r['cosine'] for r in grid})!=count or len(grid)!=count:
        raise ValueError('Incomplete MadLoop sample')
    c = data['abs_cos_max']
    virtual = []
    peak = 0.
    with (target/'events.csv').open('x') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow('energy cosine born virt pole double max_error_over_B'.split())
        for i,(row,check) in enumerate(zip(grid,checks)):
            x = float(row['cosine'])
            e = float(row['energy'])
            stratum = x/(1-x)*(count//2)*(1-c)/c
            if not (e==data['energy_GeV'] and i//2<=stratum<i//2+1 and
                    math.isclose(float(row['mu']),data['model']['scale'],rel_tol=1.e-12) and
                    check['cosine']==row['cosine'] and all(
                        abs(float(check[k]))<1.e-8 for k in ['tree','double','pole','ward'])):
                raise ValueError(f'MadLoop control failed at {e} and {x}')
            mg = [float(row[k]) for k in ('born','re','ir_re','ir2_re')]
            hc = (ctypes.c_double*4)()
            if callback(x,hc) or mg[0]<=0 or not all(map(math.isfinite,[*mg,*hc])):
                raise ValueError(f'Invalid virtual callback at {x}')
            residual = max(abs(a-b) for a,b in zip(mg,hc))/mg[0]
            if residual>2.e-8:
                raise ValueError(f'Born, finite or IR term mismatch at {x}, residual {residual}')
            writer.writerow([e,x,*hc,residual])
            peak = max(peak,residual)
            multiplicity = 2 if data.get('count_jets',False) else 1
            virtual.append(multiplicity*mg[1]*(1-x)**2/(1-c))
    # The distribution is even and the stratification is uniform in x/(1-x).
    mean,error = paired_estimate(virtual)
    return dict(mean=mean,error=error,max_error_over_B=peak,strata=count//2,draws_per_stratum=2)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('mg','ufo','inputs','output'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seed',type=int,default=27364)
    p.add_argument('--points',type=int,default=32)
    args = p.parse_args()
    if args.points<2 or args.points%2 or not 0<=args.seed<2**32:
        p.error('Use a positive even number of virtual angles and a nonnegative 32-bit seed')
    src = args.inputs.resolve(strict=True)
    data = json.loads(src.read_text())
    check_inputs(data)
    out = args.output.resolve()
    work = out/'work'
    out.mkdir(parents=True)
    work.mkdir()
    metadata = dict(data, seed=args.seed, points=args.points)
    metadata.pop('iterations',None)
    (out/'inputs.json').write_text(json.dumps(metadata,indent=2)+'\n')
    e,c = data['energy_GeV'],data['abs_cos_max']
    cmd = [sys.executable,'-B',HERE/'integrate.py',args.mg.resolve(strict=True),
           args.ufo.resolve(strict=True),'--energy',str(e),'--cut',str(c),
           '--seed',str(args.seed),'--count',str(args.points)]
    invoke(cmd,work,out/'virtual.log')
    for name in ('averaged','checks','subtractions'):
        shutil.copy2(work/(name+'.csv'),out/(name+'.csv'))
    virt = compare_angles(src,data,out,args.points)
    # Draw independently of both the host and the virtual angles.
    seed = args.seed ^ 0x629ad73b
    if seed==data['seed']:
        seed ^= 1
    # A single resolved integral serves all angles. Round up to a whole
    # number of 16-shift groups and a whole effective number per angle.
    group = math.lcm(16,args.points)
    draws = ((data['jet_draws']+group-1)//group)*group
    real = generate_real(work,dict(data,jet_draws=draws),seed)
    real['draws'] = draws
    if not all(map(math.isfinite,[*virt.values(),*real.values()])):
        raise ValueError('Nonfinite Monte Carlo weight')
    factor = 389379338.*c/(32*math.pi*e*e)
    rate = (real['born']+virt['mean']+real['unresolved']+real['hard'])*factor
    error = math.hypot(virt['error'],real['error'])*factor
    (out/'diagnostics.json').write_text(json.dumps(dict(virtual=virt,real=real),indent=2)+'\n')
    # One common real integral, not one per angle.
    (out/'rates.tsv').write_text('value_pb\terror_pb\tangles\treal_per_angle\tseed\n'
        +f"{rate}\t{error}\t{args.points}\t{draws//args.points}\t{args.seed}\n")
    print('MadGraph + MadLoop',rate,'+/-',error,'pb')
    print('Peak virtual residual/B',virt['max_error_over_B'],
          'Peak relative real residual',real['max_real_relative'])
    shutil.rmtree(work)


if __name__=='__main__':
    main()
