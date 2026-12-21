#!/usr/bin/env python3
"""Integrate inclusive massless-quark NLO QCD widths only. No resolved events or cuts."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess

from run import (DEFAULTS, HERE, ROOT, compile_calchep, compile_madevent,
                 integrate_calchep, integrate_madevent, phase_model, replace_once,
                 run, set_masses)

# Quark and antiquark flavor numbers (both positive).
CHANNELS = dict(zup=(2, 2), zdown=(1, 1), zcharm=(4, 4), zstrange=(3, 3),
                wud=(2, 1), wcs=(4, 3))
INPUTS = ('mz', 'mw', 'alpha', 'alpha_s')


def compute(args, proc):
    cmd = [args.provider, args.models, proc, *(str(getattr(args, k)) for k in INPUTS)]
    squared, width = map(float, subprocess.check_output(cmd, text=True).split())
    parent = args.mz if proc.startswith('z') else args.mw
    if not all(math.isfinite(x) and x > 0 for x in (squared, width)):
        raise ValueError(f'Invalid inclusive rate for {proc}')
    if not math.isclose(squared/(16*math.pi*parent), width, rel_tol=1e-12):
        raise ValueError(f'Inconsistent normalization for {proc}')
    return parent, squared, width


def calchep(args, proc, mass, squared):
    folder = args.output/('ch-'+proc)
    for name in ('models', 'tmp', 'so_generated', 'results'):
        (folder/'aux'/name).mkdir(parents=True)
    q, qbar = CHANNELS[proc]
    (folder/'point.hpp').write_text(
        'namespace current {\n'
        f'constexpr double mass={mass}, squared={squared};\n'
        f'constexpr int q={q}, qbar={qbar};\n'
        '}\n')
    compile_calchep(args, folder, HERE/'current')
    return integrate_calchep(folder)


def phase_legs(model, masses):
    """Declare labeled phase space with independent pole masses."""
    with (model/'particles.py').open('a') as legs, (model/'parameters.py').open('a') as parameters:
        for i, m in enumerate(masses, 1):
            variable = f'MK{i}' if m else 'ZERO'
            if m:
                parameters.write(f"""
{variable}=Parameter(name='{variable}',nature='external',type='real',value={m},
    texname='{variable}',lhablock='MASS',lhacode=[{990000+i}])
""")
            legs.write(f"""
k{i}=Particle(pdg_code={990000+i},name='k{i}',antiname='k{i}',spin=1,color=1,
    mass=Param.{variable},width=Param.ZERO,texname='k{i}',antitexname='k{i}',charge=0)
""")


def mass_settings(masses):
    return {f'MK{i}':m for i, m in enumerate(masses, 1) if m}


def generate(args, parents, daughters=(0., 0.)):
    # Scalar labels with distinguishable daughters implement precisely the
    # labeled two-body measure. The provider includes all spin and color factors.
    model = phase_model(args)
    phase_legs(model, daughters)
    (model/'vertices.py').write_text("""from object_library import all_vertices, Vertex
import particles as P
import couplings as C
import lorentz as L
V1=Vertex(name='V1',particles=[P.H,P.k1,P.k2],color=['1'],lorentz=[L.SSS1],couplings={(0,0):C.GC_1})
""")
    with (args.output/'host.mg5').open('w') as f:
        f.write('set group_subprocesses False\nimport model HCscalar-full\n')
        for key in parents:
            f.write(f'generate h > k1 k2\noutput madevent me-{key}\n')
        f.write('quit\n')
    run(['MG/bin/mg5_aMC', 'host.mg5'], args.output, 'generate.log')


def prepare(args, key, mass, daughters=(0., 0.)):
    folder = args.output/('me-'+key)
    matrix, = folder.glob('SubProcesses/P*/matrix.f')
    s = matrix.read_text()
    if not all(t in s for t in ('DATA IDEN/ 1/', 'NGRAPHS=1)', 'NCOLOR=1)', 'NCOMB=1)')):
        raise RuntimeError(f'Check phase-space normalization in {matrix}')
    start = s.index('C     BEGIN CODE', s.index('REAL*8 FUNCTION MATRIX('))
    limit = f'{mass:.17e}'.replace('e', 'D')
    # Discard every placeholder amplitude call before compiling the survey.
    matrix.write_text(s[:start]+f"""      DOUBLE PRECISION INCLUSIVE
      LOGICAL FIRST_INCLUSIVE
      SAVE INCLUSIVE,FIRST_INCLUSIVE
      DATA FIRST_INCLUSIVE/.TRUE./
      IF (FIRST_INCLUSIVE) THEN
        IF(ABS(MDL_MH-{limit}).GT.1D-8)
     $    ERROR STOP 'Re-export HEPCAT for this current mass'
        OPEN(UNIT=719,FILE='weight.dat',STATUS='OLD')
        READ(719,*) INCLUSIVE
        CLOSE(719)
        FIRST_INCLUSIVE=.FALSE.
      ENDIF
      MATRIX=INCLUSIVE
      AMP2(1)=AMP2(1)+MATRIX
      JAMP2(1)=JAMP2(1)+MATRIX
      END
""")
    # Do not write unweighted events for an analytically inclusive observable.
    replace_once(folder/'SubProcesses/unwgt.f', '      if (nw .le. 0) return',
                 '      neventswritten=0\n      return')
    set_masses(folder, mh=mass, **mass_settings(daughters))
    compile_madevent(folder, matrix.parent)
    return matrix.parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--provider', type=Path, required=True, help='hepcat-sm-current executable')
    parser.add_argument('--models', type=Path, default=ROOT/'models')
    parser.add_argument('--calchep', type=Path, help='CalcHEP 3.9.2 root')
    parser.add_argument('--madgraph', type=Path, help='MadGraph 3.8.1 root')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--process', choices=CHANNELS, nargs='+', default=list(CHANNELS))
    for key in INPUTS:
        parser.add_argument('--'+key, type=float, default=DEFAULTS[key])
    args = parser.parse_args()
    if not (args.calchep or args.madgraph):
        parser.error('Provide --calchep and/or --madgraph')
    if len(set(args.process)) != len(args.process):
        parser.error('Duplicate channels')
    for key in ('provider', 'models', 'calchep', 'madgraph'):
        if getattr(args, key):
            setattr(args, key, getattr(args, key).resolve(strict=True))
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    weights = {p: compute(args, p) for p in args.process}
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    inputs = {key:getattr(args, key) for key in INPUTS}
    (args.output/'inputs.json').write_text(json.dumps(inputs, indent=2)+'\n')
    if args.madgraph:
        parents = {p[0]: mass for p, (mass, _, _) in weights.items()}
        generate(args, parents)
        workers = {key: prepare(args, key, mass) for key, mass in parents.items()}
    with (args.output/'widths.tsv').open('w') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['channel','host','squared_GeV2','inclusive_GeV','integrated_GeV',
                         'error_GeV','evaluations','relative_difference'])
        for proc, (mass, squared, width) in weights.items():
            for host, enabled in [('n_calchep', args.calchep), ('MadEvent', args.madgraph)]:
                if not enabled:
                    continue
                if host == 'n_calchep':
                    rate, err, calls = calchep(args, proc, mass, squared)
                else:
                    grid = workers[proc[0]]/('G-'+proc)
                    grid.mkdir()
                    (grid/'weight.dat').write_text(f'{squared:.17e}\n')
                    rate, err, calls = integrate_madevent(grid)
                diff = rate/width - 1
                writer.writerow([proc, host, squared, width, rate, err, calls, diff])
                out.flush()
                print(f'{proc:10} {host:10} {rate:.12g} GeV  relative difference {diff:.3g}', flush=True)
                if not math.isfinite(diff) or abs(diff) > 1e-6:
                    raise RuntimeError(f'Failed inclusive normalization check for {proc} in {host}')


if __name__ == '__main__':
    main()
