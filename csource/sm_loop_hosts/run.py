#!/usr/bin/env python3
"""Export on-shell HEPCAT Higgs decays and measure widths with the host integrators."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
# Input order of hepcat-sm-loop. These defaults match the loop_sm comparison.
DEFAULTS = dict(mh=125., mw=80.41900244575616, mz=91.188, vev=246.21845810181634,
                alpha=1/132.507, alpha_s=.118, mt=173., mb=4.7, mc=0., ms=0.,
                mu=0., md=0., me=0., mmu=0., mtau=1.777)
FINAL = {'aa': 'a a', 'gg': 'g g', 'za': 'z a'}
SCATTER = {'ggaa': 'a a', 'ggza': 'z a', 'ggzz': 'z z', 'ggww': 'w+ w-', 'gghh': 'h h'}


def run(cmd, folder, logname, **options):
    log = folder / logname
    with log.open('w') as out:
        result = subprocess.run(cmd, cwd=folder, text=True, stdout=out,
                                stderr=subprocess.STDOUT, **options)
    if result.returncode:
        raise RuntimeError(f"{cmd[0]} exited {result.returncode}. See {log}")


def replace_once(path, old, new):
    text = path.read_text()
    if text.count(old) != 1:
        raise RuntimeError(f"Unexpected template in {path} for {old!r}")
    path.write_text(text.replace(old, new))


def compute(args, process):
    # The loop result needs evaluation only once at a specified mass shell.
    values = [str(args.point[key]) for key in DEFAULTS]
    raw = subprocess.check_output([args.hepcat, args.models, process, *values], text=True)
    squared, width = map(float, raw.split())
    if not all(math.isfinite(v) and v > 0 for v in (squared, width)):
        raise ValueError(f"Nonpositive or invalid weight for h -> {process}")
    return squared, width


def compile_calchep(args, folder, source, extra=()):
    lib = args.calchep / 'lib'
    libs = ('n_calchep.o', 'num_c.a', 'sqme_aux.so', 'lhapdf.so', 'dynamic_me.a',
            'servNoX11.a', 'serv.a', 'libSLHAplus.a', 'dummy.a', 'ntools.a')
    run([os.getenv("CXX", "c++"), '-std=c++17', '-O2', '-DNDEBUG', '-I', folder,
         '-I', source, '-I', ROOT/'source/internal/export', '-I', args.calchep/'include',
         f'-DHEPCAT_CALCHEP_ROOT="{args.calchep}"',
         ROOT/'csource/external_templates/calchep-spinas.cpp', *extra, *(lib/name for name in libs),
         f'-Wl,-rpath,{lib}', '-lm', '-lpthread', '-ldl', '-o', 'n_calchep'],
        folder, 'build.log')
    run(['./n_calchep', '-blind', '[[[[[[[[[{0'], folder, 'initialize.log')


def calchep(args, process, squared):
    """Use the ordinary numerical executable with a one-incoming-leg process."""
    folder = args.output / ('ch-' + process)
    for name in ('models', 'tmp', 'so_generated', 'results'):
        (folder / 'aux' / name).mkdir(parents=True)
    (folder / 'point.hpp').write_text(
        'namespace decay_point {\n'
        f'constexpr double mh={args.point["mh"]}, mz={args.point["mz"]};\n'
        f'constexpr double squared={squared};\n'
        f'constexpr bool gluons={int(process=="gg")}, has_z={int(process=="za")};\n'
        '}\n')
    compile_calchep(args, folder, HERE)
    return integrate_calchep(folder)


def integrate_calchep(folder):
    # Five adaptation passes then five frozen-grid passes.
    path = folder / 'session.dat'
    text, count = re.subn(r'(?m)^#Vegas_calls .*$', '#Vegas_calls 100000x5 100000x5',
                          path.read_text())
    if count != 1:
        raise RuntimeError(f'Unrecognized session in {path}')
    path.write_text(text)
    run(['./n_calchep', '-blind', '[[[[[[[[[{[[[{[[{[{]]]{0'], folder, 'vegas.log')
    row = next(line for line in path.read_text().splitlines()
               if line.startswith('#Vegas_integral '))
    var, total, _, n, frozen, count, *_ = map(float, row.split()[1:])
    if n != 5 or frozen != 1 or count <= 0 or not math.isfinite(var) or var < 0:
        raise RuntimeError(f'Invalid or incomplete VEGAS integral in {folder}')
    return total/n, math.sqrt(var)/n, int(count)


def phase_model(args):
    mg = args.output / 'MG'
    if args.madgraph in args.output.parents:
        raise ValueError('Select a work directory outside MadGraph.')
    shutil.copytree(args.madgraph, mg, symlinks=True,
                    ignore=shutil.ignore_patterns('tests', '.git', '__pycache__',
                                                  '*.pyc', 'installation-check'))
    cfg = mg/'input/mg5_configuration.txt'
    if cfg.is_symlink() or (mg/'input').is_symlink() or (mg/'models').is_symlink():
        raise ValueError('Need local MadGraph models and configuration.')
    with cfg.open('a') as f:
        f.write('\nauto_update = 0\nautomatic_html_opening = False\nnb_core = 1\n')
    model = mg/'models/HCscalar'
    model.mkdir()
    for name in ('__init__', 'function_library', 'object_library', 'coupling_orders',
                 'couplings', 'lorentz', 'particles', 'parameters'):
        shutil.copyfile(model.parent/'sm'/(name+'.py'), model/(name+'.py'))
    return model


def generate(args, scattering=False):
    """Use a private, single-channel phase-space model for MadEvent."""
    processes = [args.process] if scattering else args.process
    model = phase_model(args)
    # Only labels and color flow are used. Discard every placeholder
    # amplitude call before compiling the native survey workers.
    imports = """from object_library import all_vertices,Vertex
import particles as P
import couplings as C
import lorentz as L
"""
    vertices = """V1=Vertex(name='V1',particles=[P.a,P.a,P.H],color=['1'],lorentz=[L.VVS1],couplings={(0,0):C.GC_1})
V2=Vertex(name='V2',particles=[P.g,P.g,P.H],color=['Identity(1,2)'],lorentz=[L.VVS1],couplings={(0,0):C.GC_2})
V3=Vertex(name='V3',particles=[P.Z,P.a,P.H],color=['1'],lorentz=[L.VVS1],couplings={(0,0):C.GC_1})
"""
    if scattering:
        vertices = """V1=Vertex(name='V1',particles=[P.g,P.g,P.a,P.a],color=['Identity(1,2)'],lorentz=[L.VVVV1],couplings={(0,0):C.GC_1})
"""
        fields = {'z':'P.Z', 'a':'P.a', 'w+':'P.W__plus__', 'w-':'P.W__minus__', 'h':'P.H'}
        labels = ','.join(fields[name] for name in SCATTER[args.process].split())
        vertices = vertices.replace('P.g,P.g,P.a,P.a', 'P.g,P.g,'+labels)
        if args.process == 'gghh':
            vertices = vertices.replace('L.VVVV1', 'L.VVSS1')
        if args.process == 'ggww':
            # The parent SM UFO derives MW from Gf. This model supplies
            # phase space only, so set its W mass directly from the input.
            f = model/'parameters.py'
            text,n = re.subn(r"(?ms)^MW = Parameter\(name = 'MW',.*?^ +texname = 'M_W'\)",
                             "MW = Parameter(name='MW',nature='external',type='real',"
                             "value=80.419,texname='M_W',lhablock='MASS',lhacode=[24])",
                             f.read_text())
            if n != 1:
                raise ValueError('Unrecognized W mass declaration in SM UFO')
            f.write_text(text)
    (model/'vertices.py').write_text(imports + vertices)
    with (args.output/'host.mg5').open('w') as out:
        out.write('set group_subprocesses False\nimport model HCscalar-full\n')
        for proc in processes:
            channel = 'g g > '+SCATTER[proc] if scattering else 'h > '+FINAL[proc]
            out.write(f'generate {channel}\noutput madevent me-{proc}\n')
        out.write('quit\n')
    run(['MG/bin/mg5_aMC', 'host.mg5'], args.output, 'generate.log')
    for proc in processes:
        if not (args.output/('me-'+proc)/'bin/madevent').is_file():
            raise RuntimeError('MadEvent generation failed. See generate.log.')


def compile_madevent(folder, p):
    with (folder/'Cards/me5_configuration.txt').open('a') as out:
        out.write('\nautomatic_html_opening = False\nrun_mode = 0\nnb_core = 1\nauto_update = 0\n')
    # Compile only the survey worker, without a helicity-recycling pass
    # over the generated placeholder vertex.
    cli = folder/'bin/internal/madevent_interface.py'
    replace_once(cli, "self.compile(['madevent_forhel'], cwd=Pdir)",
                 "self.compile(['madevent'], cwd=Pdir)")
    replace_once(cli, "self.ask_run_configuration(mode='parton')\n        "
                 "self.run_card = banner_mod.RunCard(pjoin(self.me_dir, 'Cards', 'run_card.dat'))\n        "
                 "self.configure_directory(html_opening =False)",
                 "self.run_card = banner_mod.RunCard(pjoin(self.me_dir, 'Cards', 'run_card.dat'))\n        "
                 "self.configure_directory(html_opening =False)")
    # Preserve the mass shell chosen by the provider. MadEvent 3.8.1
    # otherwise rounds the mass to seven significant digits on export.
    replace_once(folder/'bin/internal/check_param_card.py',
                 "(variable, ('%e'%float(value))", "(variable, ('%.17e'%float(value))")
    sample = folder/'Source/dsample.f'
    sample.write_text(sample.read_text().replace('3e13.5','3e23.15'))
    (folder/'compile.in').write_text('compile\nquit\n')
    run(['./bin/madevent','compile.in'], folder, 'compile.log')
    if not (p/'madevent').is_file():
        raise RuntimeError(f'Build failed. See {folder}/compile.log')


def set_masses(folder, **masses):
    card = folder/'Cards/param_card.dat'
    text = card.read_text()
    for field,value in masses.items():
        text, n = re.subn(r'(?m)^( +[0-9]+ +)\S+( +# '+field.upper()+r'\s*$)',
                          lambda m: m[1]+str(value)+m[2], text)
        if n != 1:
            raise ValueError(f'{field} not found in {card}')
    card.write_text(text)
    if (folder/'bin/internal/ufomodel').is_dir():
        shutil.copyfile(card, folder/'bin/internal/ufomodel/param_card.dat')


def madevent(args, process, squared):
    """Preserve MadEvent's helicity, symmetry and phase-space machinery."""
    folder = args.output/('me-' + process)
    matrix, = folder.glob('SubProcesses/P*/matrix.f')
    p = matrix.parent
    s = matrix.read_text()
    denom = 1 if process == 'za' else 2
    if not (f'DATA IDEN/ {denom}/' in s and 'NGRAPHS=1)' in s and 'NCOLOR=1)' in s):
        raise RuntimeError(f'Unexpected normalization or channel count in {matrix}')

    def double(x):
        return f'{x:.17e}'.replace('e', 'D')

    # Each equal-helicity state has half of the spin sum, including
    # gluon colors. SMATRIX sums states and divides by IDEN for us.
    start = s.index('C     BEGIN CODE', s.index('REAL*8 FUNCTION MATRIX('))
    guard = ''
    if process == 'za':
        guard = f"""      IF(ABS(MDL_MZ-{double(args.point['mz'])}).GT.1D-8)
     $   ERROR STOP 'Re-export HEPCAT for this Z mass'
"""
    matrix.write_text(s[:start]+f"""C     HEPCAT fixed-mass spin-zero decay
      IF(ABS(MDL_MH-{double(args.point['mh'])}).GT.1D-8)
     $   ERROR STOP 'Re-export HEPCAT for this Higgs mass'
{guard}      MATRIX=0D0
      IF(NHEL(2).EQ.NHEL(3)) MATRIX={double(squared/2)}
      AMP2(1)=AMP2(1)+MATRIX
      JAMP2(1)=JAMP2(1)+MATRIX
      END
""")
    set_masses(folder, mh=args.point['mh'], mz=args.point['mz'])
    compile_madevent(folder, p)
    return integrate_madevent(p/'G1')


def integrate_madevent(grid):
    grid.mkdir(exist_ok=True)
    survey = '2000 5 3\n0.00003\n0\n1\n0\n1\n'
    (grid/'input_app.txt').write_text(survey)
    run(['../madevent'], grid, 'survey.log', input=survey)
    row = (grid/'results.dat').read_text().splitlines()[0].split()
    value, error, count, iterations = float(row[9]), float(row[2]), int(row[3]), int(row[5])
    if count <= 0 or iterations < 3 or not math.isfinite(error) or error < 0:
        raise RuntimeError(f'Invalid or incomplete MadEvent integral in {grid}')
    return value, error, count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hepcat', type=Path, required=True, help='Built hepcat-sm-loop executable')
    parser.add_argument('--models', type=Path, default=ROOT/'models')
    parser.add_argument('--calchep', type=Path, help='CalcHEP 3.9.2 root')
    parser.add_argument('--madgraph', type=Path, help='MadGraph 3.8.1 root for MadEvent')
    parser.add_argument('--output', type=Path, required=True, help='New directory for the hosts and results')
    parser.add_argument('--process', choices=FINAL, nargs='+', default=list(FINAL))
    for name, default in DEFAULTS.items():
        parser.add_argument('--'+name, type=float, default=default, help=f'Default {default}')
    args = parser.parse_args()
    if not (args.calchep or args.madgraph):
        parser.error('Provide --calchep and/or --madgraph')
    if len(set(args.process)) != len(args.process):
        parser.error('Duplicate decay channels')
    args.point = {key: getattr(args, key) for key in DEFAULTS}
    for name, x in args.point.items():
        optional = name in ('mt','mb','mc','ms','mu','md','me','mmu','mtau')
        if not math.isfinite(x) or x < 0 or (not optional and x == 0):
            parser.error(f'Invalid value for --{name}')
    if 'za' in args.process and args.mh <= args.mz:
        parser.error('The on-shell Z photon channel requires mh > mz')
    for name in ('hepcat', 'models', 'calchep', 'madgraph'):
        if getattr(args, name):
            setattr(args, name, getattr(args, name).resolve(strict=True))
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    weights = {proc: compute(args, proc) for proc in args.process}
    (args.output/'inputs.json').write_text(json.dumps(args.point, indent=2)+'\n')
    if args.madgraph:
        generate(args)
    with (args.output/'widths.tsv').open('w') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['channel','host','squared_GeV2','analytic_GeV','integrated_GeV',
                         'error_GeV','evaluations','relative_difference'])
        for proc, (squared, width) in weights.items():
            for name, runner in [('calchep', calchep), ('madgraph', madevent)]:
                if not getattr(args, name):
                    continue
                host = 'MadEvent' if runner == madevent else 'n_calchep'
                rate, err, calls = runner(args, proc, squared)
                diff = rate/width - 1
                writer.writerow([proc, host, squared, width, rate, err, calls, diff])
                out.flush()
                print(f'h -> {FINAL[proc]}   {host:10}  {rate:.12g} GeV  relative difference {diff:.3g}', flush=True)
                # MadEvent 3.8.1 genps.f uses pi=3.1415926d0.
                if not math.isfinite(diff) or abs(diff) > 1e-6:
                    raise RuntimeError(f'Failed width check for {proc} in {host}')


if __name__ == '__main__':
    main()
