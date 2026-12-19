#!/usr/bin/env python3
"""Integrate subtracted real radiation or a resolved three-parton width in Z and W decays."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess

from currents import CHANNELS, INPUTS
from run import (DEFAULTS, HERE, ROOT, compile_calchep, compile_madevent, integrate_calchep,
                 phase_model, replace_once, run, set_masses)


def generate(args, parents):
    model = phase_model(args)
    with (model/'particles.py').open('a') as f:
        for n in (1, 2, 3):
            f.write(f"""
k{n} = Particle(pdg_code={990000+n},name='k{n}',antiname='k{n}',spin=1,color=1,
              mass=Param.ZERO,width=Param.ZERO,texname='k{n}',antitexname='k{n}',charge=0)
""")
    (model/'vertices.py').write_text("""from object_library import all_vertices, Vertex
import particles as P
import couplings as C
import lorentz as L
V1=Vertex(name='V1',particles=[P.H,P.k1,P.k2,P.k3],color=['1'],lorentz=[L.SSSS1],couplings={(0,0):C.GC_1})
""")
    with (args.output/'host.mg5').open('w') as f:
        f.write('set group_subprocesses False\nimport model HCscalar-full\n')
        for key in parents:
            f.write(f'generate h > k1 k2 k3\noutput madevent me-{key}\n')
        f.write('quit\n')
    run(['MG/bin/mg5_aMC', 'host.mg5'], args.output, 'generate.log')


def prepare(args, key, mass):
    folder = args.output/('me-'+key)
    matrix, = folder.glob('SubProcesses/P*/matrix.f')
    s = matrix.read_text()
    if not all(t in s for t in ('DATA IDEN/ 1/', 'NGRAPHS=1)', 'NCOLOR=1)', 'NCOMB=1)')):
        raise RuntimeError(f'Check phase-space normalization in {matrix}')
    start = s.index('C     BEGIN CODE', s.index('REAL*8 FUNCTION MATRIX('))
    matrix.write_text(s[:start]+"""      INTERFACE
        FUNCTION HC_REAL(X,Y,B,M,A,C,I)
     $    BIND(C,NAME='hepcat_current_real')
          USE ISO_C_BINDING
          REAL(C_DOUBLE),VALUE:: X,Y,B,M,A,C
          INTEGER(C_INT),VALUE:: I
          REAL(C_DOUBLE):: HC_REAL
        END FUNCTION HC_REAL
      END INTERFACE
      DOUBLE PRECISION XB(2),HB,HM,HA,HC
      INTEGER HSLOT,HPIECE
      SAVE HB,HM,HA,HC,HPIECE
      IF (FIRST) THEN
        OPEN(UNIT=719,FILE='weight.dat',STATUS='OLD')
        READ(719,*) HB,HM,HA,HC,HPIECE
        CLOSE(719)
        IF(ABS(MDL_MH-HM).GT.1D-8)
     $    ERROR STOP 'Re-export HEPCAT for this current mass'
        FIRST=.FALSE.
      ENDIF
      DO HSLOT=1,2
        XB(HSLOT)=2D0*(P(0,1)*P(0,HSLOT+1)-
     $    DOT_PRODUCT(P(1:3,1),P(1:3,HSLOT+1)))/(HM*HM)
      ENDDO
      MATRIX=HC_REAL(XB(1),XB(2),HB,HM,HA,HC,HPIECE)
      IF (HPIECE.NE.1) MATRIX=-MATRIX
      IF (.NOT.(MATRIX.GE.0D0)) ERROR STOP 'Bad real weight'
      AMP2(1)=AMP2(1)+MATRIX
      JAMP2(1)=JAMP2(1)+MATRIX
      END
""")
    mk = folder/'SubProcesses/makefile'
    replace_once(mk,'$(BIASDEPENDENCIES) -fopenmp\n\n$(PROG)_forhel',
                 f'$(BIASDEPENDENCIES) -fopenmp "{args.library}" "-Wl,-rpath,{args.library.parent}"\n\n$(PROG)_forhel')
    replace_once(folder/'SubProcesses/unwgt.f', '      if (nw .le. 0) return',
                 '      neventswritten=0\n      return')
    set_masses(folder, mh=mass)
    compile_madevent(folder, matrix.parent)
    return matrix.parent


def madevent(worker, proc, piece, data):
    grid = worker/f'G-{proc}-{piece}'
    grid.mkdir()
    (grid/'weight.dat').write_text(data)
    survey = '50000 5 3\n0.00001\n0\n1\n0\n1\n'
    (grid/'input_app.txt').write_text(survey)
    run(['../madevent'], grid, 'survey.log', input=survey)
    row = (grid/'results.dat').read_text().splitlines()[0].split()
    value, error, count, iterations = float(row[9]), float(row[2]), int(row[3]), int(row[5])
    if count <= 0 or iterations < 3:
        raise RuntimeError(f'Incomplete survey in {grid}')
    return value, error, count


def calchep(args, proc, mass, piece, data):
    folder = args.output/('ch-'+proc)
    if not folder.exists():
        for name in ('models', 'tmp', 'so_generated', 'results'):
            (folder/'aux'/name).mkdir(parents=True)
        q, qbar = CHANNELS[proc]
        (folder/'point.hpp').write_text(
            'namespace current {\n'
            f'constexpr double mass={mass};\n'
            f'constexpr int q={q}, qbar={qbar};\n'
            '}\n')
        (folder/'weight.dat').write_text(data)
        compile_calchep(args, folder, HERE/'current_real',
                        [args.library, f'-Wl,-rpath,{args.library.parent}'])
        (folder/'initial.dat').write_text((folder/'session.dat').read_text())
    (folder/'weight.dat').write_text(data)
    (folder/'session.dat').write_text((folder/'initial.dat').read_text())
    value = integrate_calchep(folder)
    for name in ('session.dat', 'weight.dat', 'vegas.log'):
        (folder/f'{piece}-{name}').write_text((folder/name).read_text())
    return value


def provider_terms(args, proc):
    cmd = [args.provider, args.models, proc, *(str(getattr(args, k)) for k in INPUTS),
           '--terms']
    values = list(map(float, subprocess.check_output(cmd, text=True).split()))
    if len(values) != 10 or not all(math.isfinite(x) for x in values):
        raise RuntimeError(f'Unexpected current provider output for {proc}')
    if abs(values[3]+values[6]) > 1e-12 or abs(values[4]+values[7]) > 1e-12:
        raise RuntimeError(f'Uncancelled virtual and integrated dipole poles for {proc}')
    return values


def summarize(args):
    """Recombine the two-body finite terms with each numerical real integral."""
    rows = {}
    with (args.output/'real.tsv').open() as source:
        for row in csv.DictReader(source, delimiter='\t'):
            key = row['channel'], row['host']
            rows.setdefault(key, {})[int(row['piece'])] = row
    with (args.output/'widths.tsv').open('w') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['channel', 'host', 'born_GeV', 'virtual_plus_dipoles_GeV',
                         'inclusive_GeV', 'inclusive_error_GeV', 'analytic_inclusive_GeV',
                         'two_jet_GeV', 'two_jet_error_GeV', 'three_jet_GeV', 'three_jet_error_GeV'])
        for (proc, label), pieces in rows.items():
            mass = args.mz if proc[0] == 'z' else args.mw
            terms = provider_terms(args, proc)
            if any(float(row['born_GeV2']) != terms[2] for row in pieces.values()):
                raise RuntimeError('Provider inputs changed during integration')
            born = terms[2]/(16*math.pi*mass)
            correction = born*args.alpha_s*(4/3)/(2*math.pi)*(terms[5]+terms[8])
            real, resolved, veto = [float(pieces[i]['width_GeV']) for i in range(3)]
            dr, ds, dv = [float(pieces[i]['error_GeV']) for i in range(3)]
            inclusive = born + correction + real
            two_jet = born + correction + veto
            if abs(inclusive-terms[1]) > 6*dr:
                raise RuntimeError(f'Inclusive QCD width disagrees for {proc} in {label}')
            writer.writerow([proc, label, born, correction, inclusive, dr, terms[1],
                             two_jet, dv, resolved, ds])


def integrate(args, workers):
    with (args.output/'real.tsv').open('w') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['channel','host','piece','born_GeV2','width_GeV','error_GeV',
                         'calls','normalized','normalized_error'])
        for proc in args.process:
            mass = args.mz if proc[0] == 'z' else args.mw
            born = provider_terms(args, proc)[2]
            norm = born/(16*math.pi*mass)*args.alpha_s*(4/3)/(2*math.pi)
            if not math.isfinite(norm) or norm <= 0:
                raise RuntimeError('Expected positive Born normalization')
            for label, enabled in [('MadEvent',args.madgraph), ('n_calchep',args.calchep)]:
                if not enabled:
                    continue
                result = []
                for piece in (0, 1, 2):
                    data = f'{born} {mass} {args.alpha_s} {args.ycut} {piece}\n'
                    if label == 'MadEvent':
                        width, err, count = madevent(workers[proc[0]], proc, piece, data)
                    else:
                        width, err, count = calchep(args, proc, mass, piece, data)
                    if not (math.isfinite(width) and width > 0 and math.isfinite(err) and err > 0):
                        raise RuntimeError(f'Invalid {label} integral {width} +/- {err}')
                    # R-D and the vetoed remainder are everywhere nonpositive.
                    # Both hosts integrate positive weights. Restore the sign here.
                    if piece != 1:
                        width = -width
                    result.append((width, err))
                    writer.writerow([proc,label,piece,born,width,err,count,width/norm,err/norm])
                    out.flush()
                    print(f'{proc} {label} {piece}  {width:.10g} +/- {err:.2g} GeV  '
                          f'normalized {width/norm:.8g} +/- {err/norm:.2g}',flush=True)
                if abs(result[0][0]+.5*norm)>6*result[0][1]:
                    raise RuntimeError(f'R-D failed normalization check for {proc} in {label}')
                split = result[0][0]-result[1][0]-result[2][0]
                if abs(split)>6*sum(e for _,e in result):
                    raise RuntimeError(f'Jet split failed for {proc} in {label}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--provider', type=Path, required=True, help='hepcat-sm-current executable')
    parser.add_argument('--library', type=Path, required=True, help='HEPCAT real-emission library')
    parser.add_argument('--models', type=Path, default=ROOT/'models')
    parser.add_argument('--calchep', type=Path, help='CalcHEP 3.9.2 root')
    parser.add_argument('--madgraph', type=Path, help='MadGraph 3.8.1 root')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--process', choices=CHANNELS, nargs='+', default=list(CHANNELS))
    parser.add_argument('--ycut', type=float, default=.1)
    for key in INPUTS:
        parser.add_argument('--'+key, type=float, default=DEFAULTS[key])
    args = parser.parse_args()
    if not (args.calchep or args.madgraph):
        parser.error('Provide --calchep and/or --madgraph')
    if len(set(args.process)) != len(args.process) or not 0 < args.ycut < 1/3:
        parser.error('Expected distinct channels and 0 < ycut < 1/3')
    if not all(math.isfinite(getattr(args, k)) and getattr(args, k)>0 for k in INPUTS):
        parser.error('Masses and couplings must be positive and finite')
    if args.mw >= args.mz:
        parser.error('Expected MW < MZ')
    for key in ('provider', 'library', 'models', 'calchep', 'madgraph'):
        if getattr(args, key):
            setattr(args, key, getattr(args, key).resolve(strict=True))
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output/'inputs.json').write_text(json.dumps(vars(args),indent=2,default=str)+'\n')
    workers = {}
    if args.madgraph:
        parents = {p[0]: getattr(args, 'm'+p[0]) for p in args.process}
        generate(args, parents)
        workers = {key: prepare(args, key, mass) for key, mass in parents.items()}
    integrate(args, workers)
    summarize(args)


if __name__ == '__main__':
    main()
