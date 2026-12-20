#!/usr/bin/env python3
"""Independent MadLoop photonic vertex and box checks at massive kinematics."""
import argparse
from math import acosh, isclose, isfinite, log, pi, sqrt
from pathlib import Path
import csv
import os
import re
import shlex
import shutil
import struct
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'ew-charged-pair-madloop'))
import physical


def prepare(source):
    if Path.cwd().is_relative_to(source) or any(Path.cwd().iterdir()):
        raise ValueError('Start in an empty folder outside MadGraph')
    if 'version = 3.8.1\n' not in (source/'VERSION').read_text():
        raise ValueError('This test uses MG5_aMC 3.8.1')
    shutil.copytree(source, 'MG', symlinks=True,
                    ignore=shutil.ignore_patterns('__pycache__', '*.pyc', 'installation-check'))
    Path('home').mkdir()
    makefile = Path('MG/vendor/IREGI/src/makefile_ML5_lib')
    if makefile.is_file() and not makefile.is_symlink():
        makefile.write_text(makefile.read_text().replace('\nFFLAGS=-O -g ', '\nFFLAGS=-O0 '))
    config = Path('MG/input/mg5_configuration.txt')
    if config.is_symlink():
        raise ValueError('Use an installation with a local configuration')
    with config.open('a') as output:
        output.write('\nauto_update = 0\nautomatic_html_opening = False\nnb_core = 1\n')


def model():
    # Retain MadGraph's independent tree vertices and Lorentz structures.
    # Use the same Abelian OS convention as qedmodel.py.
    source = Path('MG/models/loop_sm')
    dest = Path('MG/models/VectorPhoton')
    dest.mkdir()
    for f in source.glob('*.py'):
        shutil.copyfile(f, dest/f.name)

    def read(key):
        return (source/(key+'.py')).read_text()

    def write(key, text):
        (dest/(key+'.py')).write_text(text)

    s = read('coupling_orders')
    write('coupling_orders', s[:s.index('QCD =')]+"""
QED=CouplingOrder(name='QED',hierarchy=2,expansion_order=99,perturbative_expansion=1)
QCD=CouplingOrder(name='QCD',hierarchy=1,expansion_order=99,perturbative_expansion=0)
""")
    s = read('vertices')
    write('vertices', s[:s.index('# ===')]+s[s.index('V_18 ='):s.index('V_19 =')]
          +s[s.index('V_23 ='):s.index('V_27 =')].replace('Identity(1,2)', '1'))
    # The color line is a spectator for this photon correction. Use a
    # single final color, restoring the trivial multiplicity in the CSV.
    particles = read('particles').split('# Wavefunction renormalization')[0]
    j = particles.index('t = Particle(pdg_code = 6,')
    particles = particles[:j] + particles[j:].replace('color = 3,','color = 1,',1)
    # Avoid a minus sign in the generated external-leg counterterm name.
    particles = particles.replace("'e-'", "'eminus'").replace("'e+'", "'eplus'")
    write('particles', particles+"""
e__minus__.loop_particles = [[[11,22]]]
e__minus__.counterterm = {(1,0,0):CTParam.eWave.value}
t.loop_particles = [[[6,22]]]
t.counterterm = {(1,0,0):CTParam.tWave.value}
""")
    write('CT_parameters', read('CT_parameters').split('################')[0]+"""
def external(name, mass, charge_squared):
    u = '('+charge_squared+'*ee**2/(16.0*cmath.pi**2))'
    B = '(4.0-3.0*reglog('+mass+'**2/MU_R**2))'
    return CTParameter(name=name, type='real', texname=name,
                       value={-1:'-1.5*'+u, 0:'-0.5*'+u+'*'+B})
eWave = external('eWave','Me','1.0')
tWave = external('tWave','MT','(4.0/9.0)')
""")
    write('CT_couplings', read('CT_couplings').split('################')[0]+"""
def vertex(name, q):
    return Coupling(name=name, order={'QED':3},
        value='-2.0*complex(0,1)*('+q+')**3*ee**3/(16.0*cmath.pi**2)')
ePhoton = vertex('ePhoton','-1.0')
tPhoton = vertex('tPhoton','2.0/3.0')
""")
    write('CT_vertices', read('CT_vertices').split('################')[0]+"""
def vertex(name, fbar, f, color, coefficient):
    return CTVertex(name=name, particles=[fbar,f,P.A], color=[color], lorentz=[L.FFV1],
        loop_particles=[[[f,P.A]]], couplings={(0,0,0):coefficient}, type='R2')
R2eeA = vertex('R2eeA',P.e__plus__,P.e__minus__,'1',C.ePhoton)
R2ttA = vertex('R2ttA',P.t__tilde__,P.t,'1',C.tPhoton)
""")


def export():
    script = """set automatic_html_opening False
set auto_update 0
set nb_core 1
set output_dependencies external
set ninja None
set collier None
set gauge Feynman
import model VectorPhoton-full -modelname
generate eminus eplus > t t~ [virt=QED] --loop_filter=n>2
output standalone photo2 -f
quit
"""
    Path('photo.mg5').write_text(script)
    with Path('photo.log').open('w') as output:
        subprocess.run(['MG/bin/mg5_aMC', 'photo.mg5'], stdout=output,
                       stderr=subprocess.STDOUT, check=True)


POINTS = [(e, u) for e in (400., 500., 750.) for u in (-.79, -.64, -.3, 0., .3, .64, .79)]


def compile_probe(name):
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    if not re.search(r'DATA IDEN/\s*4/', (folder/'loop_matrix.f').read_text()):
        raise ValueError('Expected an average over four incoming spin combinations')
    card = Path(name, 'Cards/param_card.dat')
    params = physical.inputs()
    values = {k: params[k] for k in ('Me','MT','MZ','MH','MU_R','yme','ymt','aEWM1')}
    sw2 = 1-(params['MW']/params['MZ'])**2
    gf = (pi/params['aEWM1'])/(2**.5*sw2*params['MW']**2)
    text = physical.set_card(card.read_text(), values)
    text, n = re.subn(r'(?m)^( +2 +)\S+( +# Gf *)$', lambda m: m[1]+format(gf, '.14e')+m[2], text)
    if n != 1:
        raise ValueError('Expected one Gf')
    card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+', r'\g<1>0.0', text))
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    (folder/'check_sa.o').unlink(missing_ok=True)
    shutil.copyfile(HERE/'virtual.f', folder/'check_sa.f')
    with Path(name+'.build').open('w') as build:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True, stdout=build,
                           stderr=subprocess.STDOUT)
    return folder


def compile_invariant_wrapper():
    """Preserve the known shell invariants at the CutTools scalar boundary."""
    source = Path('MG/vendor/CutTools/src/cts/cts_loopfunctions.f90').read_text()
    begin = source.index('  subroutine get_mp_bloop')
    pars = physical.inputs()
    # In this scan the other nonzero scalar arguments are s, t and u.
    # The small absolute threshold unambiguously identifies external shells.
    squares = [pars[key]**2 for key in ('Me', 'MM', 'MTA', 'MT')]
    def restore(m):
        key = m[1]
        terms = [m[0]]
        for q in squares:
            terms.append(f'    if (abs({key}-{q}_16)<1.e-9_16) {key}=real({q}_8,16)')
        return '\n'.join(terms)
    mp, count = re.subn(r'call contr\(.*?,(k\d+)\)', restore, source[begin:])
    if count != 10:
        raise ValueError('Unexpected CutTools invariant construction')
    Path('fixed.f90').write_text(source[:begin]+mp)
    inc = Path('MG/vendor/CutTools/includects').resolve()
    subprocess.run(['gfortran', '-fPIC', '-O2', '-I'+str(inc), '-c', 'fixed.f90'], check=True)


def link_invariant_probe(folder):
    # Link a second executable. The unmodified CutTools build remains available.
    lines = Path(folder.parents[1].name+'.build').read_text().splitlines()
    link, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    link.insert(link.index('-lcts'), str(Path('fixed.o').resolve()))
    link[link.index('-o')+1] = 'check_invariants'
    subprocess.run(link, cwd=folder, check=True)


    # The generated MP_REGLOG constructs a complex number without KIND
    # when its argument is real, narrowing m^2/mu^2 to default real.
    # Link one more copy with that conversion explicitly kept at kind 16.
    src = folder.parents[1]/'Source/MODEL'
    functions = (src/'model_functions.f').read_text()
    start = functions.index('FUNCTION MP_REGLOG(ARG_IN)')
    pos = functions.index('ARG=CMPLX(REAL(ARG,KIND=16),0.0E0_16)', start)
    if pos-start > 500:
        raise ValueError('Unexpected MP_REGLOG')
    (src/'precise.f').write_text(functions[:pos]+functions[pos:].replace(
        '0.0E0_16)', '0.0E0_16,KIND=16)', 1))
    subprocess.run(['gfortran', '-fPIC', '-ffixed-line-length-132', '-c', 'precise.f'],
                   cwd=src, check=True)
    link.insert(link.index('-lmodel'), str((src/'precise.o').resolve()))
    link[link.index('-o')+1] = 'check_precision'
    subprocess.run(link, cwd=folder, check=True)


def log_rounding_error(mass):
    # Prediction for the external wave terms only. This is a diagnostic,
    # never applied to any output numbers. Scalar exchange also has Yukawa logs.
    pars = physical.inputs()
    def wave(m, q):
        x = (m/pars['MU_R'])**2
        narrowed, = struct.unpack('f', struct.pack('f', x))
        return 6*q*q*log(narrowed/x)/(4*pi*pars['aEWM1'])
    return wave(mass, 1) + wave(pars['MT'], 2/3)


def scan(folder, mass, step, mode=4, threshold=1.e-9, probe='check'):
    name = folder.parents[1].name
    card = Path(name, 'Cards/MadLoopParams.dat')
    text = card.read_text()
    for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                           UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                           CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools='.TRUE.').items():
        text, n = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
        if n != 1:
            raise ValueError('Expected one '+key)
    card.write_text(text)
    params = Path(name, 'Cards/param_card.dat')
    params.write_text(physical.set_card(params.read_text(), dict(Me=mass, yme=mass)))
    data = f'{threshold} {step}'+'\n'+''.join(f'{e} {u}\n' for e, u in POINTS)
    run = subprocess.run(['./'+probe], cwd=folder, input=data, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    name += '-'+probe
    Path(f'{name}-{mass}-{mode}-{step}-{threshold}.raw').write_text(run.stdout)
    run.check_returncode()
    rows = [list(map(float, line.split()[1:])) for line in run.stdout.splitlines() if line.startswith('VIRTUAL')]
    if len(rows) != len(POINTS):
        raise ValueError('Missing virtual results')
    results = []
    for (e, u), (mu, b, finite, single, double, status) in zip(POINTS, rows):
        if (status != 120 or mu != physical.inputs()['MU_R'] or b <= 0
                or not all(map(isfinite, (b, double, single, finite)))):
            raise ValueError(f'Failed MadLoop calculation at {e}, {u}')
        results.append(['et', e, u, mu, 3*b, 3*double, 3*single, 3*finite])
    return results


def neutral_model():
    """Add all three neutral weak exchanges and their QED vertex terms."""
    source = Path('MG/models/loop_sm')
    dest = Path('MG/models/NeutralPhoton')
    shutil.copytree('MG/models/VectorPhoton',dest,ignore=shutil.ignore_patterns('*.pkl','__pycache__'))
    definitions = (source/'vertices.py').read_text()
    couplings = (source/'couplings.py').read_text()
    # Read the existing SM tree definitions. Augment each charged vertex
    # by the Abelian part of the mixed corrections in loop_sm.
    neutral = {52:('e',True), 56:('t',True), 57:('e',False), 68:('t',False),
               1101:('e',True), 1139:('t',True)}
    with (dest/'vertices.py').open('a') as trees, (dest/'CT_vertices.py').open('a') as terms, \
         (dest/'CT_couplings.py').open('a') as coeff:
        for vid, (f, scalar) in neutral.items():
            start = definitions.index(f'V_{vid} =')
            original = definitions[start:definitions.index('})', start)+2].replace('Identity(1,2)', '1')
            print(original, file=trees)
            field, charge = ('e__minus__','1.0') if f=='e' else ('t','(4.0/9.0)')
            for kind in (('R2','UV') if scalar else ('R2',)):
                text = original.replace(' = Vertex(', ' = CTVertex(').replace(f'V_{vid}', f'V_{kind}_{vid}')
                text = text.replace('couplings =', f"type='{kind}', loop_particles=[[[P.A,P.{field}]]], couplings =")
                for k, code in enumerate(re.findall(r'C\.(GC_\d+)', original)):
                    expr = re.search(r'\b'+code+r" = Coupling\([^\n]+\n\s+value = '([^']+)'", couplings)[1]
                    # R2MixedFactor = -2 Q^2 e^2/(16 pi^2), doubled for a scalar.
                    factor = f'(-{4 if scalar else 2}.0*{charge}*ee**2/(16.0*cmath.pi**2))'
                    if kind=='UV':
                        factor = f'(2.0*{f}Wave)'
                    key = f'{kind}X{vid}X{k}'
                    value = '('+expr+')*'+factor
                    print(f"{key}=Coupling(name='{key}',value='{value}',order={{'QED':3}})", file=coeff)
                    text = text.replace(f'(0,{k}):C.{code}', f'(0,{k},0):C.{key}')
                print(text, file=terms)


def neutral_export():
    script = Path('photo.mg5').read_text().replace('VectorPhoton-full','NeutralPhoton-full')
    script = script.replace('n>2', '(n>2)*(loop_pdgs.count(22)>0)').replace('standalone photo2','standalone neutral2')
    Path('neutral.mg5').write_text(script)
    with Path('neutral.log').open('w') as output:
        subprocess.run(['MG/bin/mg5_aMC', 'neutral.mg5'], stdout=output,
                       stderr=subprocess.STDOUT, check=True)


def check_poles(rows, mass):
    # Pairwise soft coefficients in units of the spin-averaged Born.
    pars = physical.inputs()
    top = pars['MT']
    def angular(x):
        return acosh(x)/sqrt(1-x**-2)
    for _, energy, u, _, born, double, single, _ in rows:
        s = energy**2
        vv = sqrt((1-4*mass**2/s)*(1-4*top**2/s))
        a = angular(s/(2*mass**2)-1)
        b = angular(s/(2*top**2)-1)
        odd = angular(s*(1-vv*u)/(4*mass*top))-angular(s*(1+vv*u)/(4*mass*top))
        pole = (2*(a-1)+(8/9)*(b-1)-(8/3)*odd)/(2*pi*pars['aEWM1'])
        if abs(double/born)>1.e-13 or not isclose(single/born, pole, rel_tol=1.e-10):
            raise ValueError(f'Pole mismatch at mass={mass}, E={energy}, cos={u}')


HEADER = 'channel energy costheta mu born double_pole single_pole finite'.split()


def save(file, header, rows):
    with Path(file).open('w') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow(header)
        out.writerows(rows)


def run():
    diagnostics, stable, precise = [], [], []
    compile_invariant_wrapper()
    counts = dict(photo='1 Born, 4 loops, 2 R2, 8 UV', neutral='4 Born, 22 loops, 8 R2, 40 UV')
    for name, file in [('photo', 'virtual'), ('neutral', 'neutral')]:
        if 'Contributing diagrams generated: '+counts[name] not in Path(name+'.log').read_text():
            raise ValueError('Unexpected MadLoop contribution count for '+name)
        folder = compile_probe(name+'2')
        link_invariant_probe(folder)
        masses = physical.inputs()
        for mass in (masses['Me'], masses['MM'], masses['MTA']):
            axis = scan(folder, mass, 0)
            shell = scan(folder, mass, 2)
            fixed = scan(folder, mass, 0, probe='check_invariants')
            repeat = scan(folder, mass, 2, mode=5, threshold=1.e-8, probe='check_invariants')
            high = scan(folder, mass, 0, probe='check_precision')
            high_repeat = scan(folder, mass, 2, mode=5, threshold=1.e-8, probe='check_precision')
            check_poles(high, mass)
            check_poles(high_repeat, mass)
            spread = max(abs((a[-1]-b[-1])/b[4]) for a, b in zip(high, high_repeat))
            if spread > 2.e-11:
                raise ValueError('Unstable full precision calculation')
            if name == 'photo':
                rounding = log_rounding_error(mass)
                error = max(abs((a[-1]-b[-1])/b[4]-rounding) for a, b in zip(fixed, high))
                print('Predicted wave rounding/Born', rounding, 'error', error, flush=True)
                if error > 5.e-14:
                    raise ValueError('Unexpected log rounding effect')
            check_poles(fixed, mass)
            check_poles(repeat, mass)
            delta = max(abs((a[-1]-b[-1])/b[4]) for a, b in zip(repeat, fixed))
            print(name, 'invariant rotation shift/Born', mass, delta, flush=True)
            if delta > 2.e-11:
                raise ValueError('Unstable invariant calculation')
            check_poles(axis, mass)
            check_poles(shell, mass)
            difference = max(abs((a[-1]-b[-1])/b[4]) for a, b in zip(axis, shell))
            print(name, 'beam mass', mass, 'max orientation shift/Born', difference, flush=True)
            if mass == masses['Me']:
                reverse = scan(folder, mass, 4, mode=5, threshold=1.e-8)
                check_poles(reverse, mass)
                delta = max(abs((a[-1]-b[-1])/b[4]) for a, b in zip(reverse, shell))
                print(name, 'reversed propagators and rotated beams', delta, flush=True)
                if delta > 2.e-11:
                    raise ValueError('Unstable finite coefficient')
                save(file+'_precision.csv', HEADER, high)
                save(file+'_invariants.csv', HEADER, fixed)
                save(file+'.csv', HEADER, axis)
                save(file+'_shell.csv', HEADER, shell)
            else:
                precise.extend([[name, mass, *a] for a in high])
                stable.extend([[name, mass, *a] for a in fixed])
                diagnostics.extend([[name, mass, *a, b[-1]] for a, b in zip(shell, axis)])
    save('mass_scan_precision.csv', ['exchange','mass',*HEADER], precise)
    save('mass_scan_invariants.csv', ['exchange','mass',*HEADER], stable)
    save('mass_scan.csv', ['exchange','mass',*HEADER,'axis_finite'], diagnostics)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mg', type=Path)
    p.add_argument('--reuse', action='store_true', help='Reuse previously generated exports')
    args = p.parse_args()
    os.environ.update(HOME=str(Path('home').resolve()), MAKEFLAGS='-j1',
                      OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    if not args.reuse:
        prepare(args.mg.resolve())
        model()
        neutral_model()
        export()
        neutral_export()
    run()
