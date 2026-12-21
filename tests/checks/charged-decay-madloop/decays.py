#!/usr/bin/env python3
"""Independent MadLoop reference for the massive two-fermion decays."""
import argparse
import csv
from contextlib import ExitStack
from functools import lru_cache
from itertools import product
from math import fsum, isfinite, log, pi
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'neutral-massive-madloop'))
import neutral

physical = neutral.physical
FIELDS = {
    'e': ('e-', 'e+', 'Me'), 'm': ('mu-', 'mu+', 'MM'),
    'l': ('ta-', 'ta+', 'MTA'), 'u': ('u', 'u~', 'MU'),
    'd': ('d', 'd~', 'MD'), 's': ('s', 's~', 'MS'),
    'c': ('c', 'c~', 'MC'), 'b': ('b', 'b~', 'MB'),
}
QUARKS = 'udscb'


def cases(parent):
    if parent in ('h', 'z'):
        for i, (f, g, m) in FIELDS.items():
            for sector in (('EW', 'QCD') if i in QUARKS else ('EW',)):
                process = f'{parent} > {f} {g}'
                yield parent+'_'+i+'_'+sector, process, ('M'+parent.upper(), m, m)
    elif parent == 'w':
        for tag, first, down in [('e','ve','e'), ('m','vm','m'), ('l','vt','l'),
                                 ('u','u','d'), ('c','c','s')]:
            second, anti, b = FIELDS[down]
            a = FIELDS[tag][2] if tag in QUARKS else '0'
            for sector in (('EW','QCD') if tag in QUARKS else ('EW',)):
                yield 'w_'+tag+'+_'+sector, f'w+ > {first} {anti}', ('MW', a, b)
                yield 'w_'+tag+'-_'+sector, f'w- > {second} {first}~', ('MW', b, a)
    elif parent == 't':
        for sector in ('EW','QCD'):
            yield 't_t_'+sector, 't > b w+', ('MT','MB','MW')
            yield 't_antiT_'+sector, 't~ > w- b~', ('MT','MW','MB')


def decode(name):
    # Keep the two top project paths distinct on case-insensitive disks.
    parent, label, sector = name.split('_')
    return parent, 'T' if label=='antiT' else label, sector


def prepare(mg, ufo):
    physical.pair.four.prepare(mg.resolve(), ufo.resolve())
    src = Path('MG/models/loop_qcd_qed_sm')
    dest = Path('MG/models/FullDecays')
    dest.mkdir()
    for f in src.glob('*.py'):
        shutil.copyfile(f, dest/f.name)
    # The stock UV shifts assume vanishing light masses. Keep all
    # native local rational terms and use massive external shifts.
    for key, end in [('particles', '# Wavefunction renormalization'),
                     ('CT_parameters', '# UV vertices'),
                     ('CT_vertices', '# UV vertices'),
                     ('CT_couplings', '# UV couplings')]:
        path = dest/(key+'.py')
        text = path.read_text()
        path.write_text(text[:text.index(end)])


def export(name, process):
    order = 'QCD' if name.endswith('_QCD') else 'QED'
    physical.pair.generate(name, ['import model FullDecays-full',
                                  f'generate {process} [virt={order}]'])
    print('Generated', name, flush=True)


ANGLES = (.6, -.27)
FAMILIES = {
    'h': (1, 4, (1, 1, 1)), 'z': (3, 12, (2, 1, 1)),
    'w': (3, 12, (2, 1, 1)), 't': (2, 12, (1, 1, 2))}


@lru_cache(None)
def build_shell(compiler):
    """Restore exact external invariant inputs in the scalar integrals."""
    values = physical.inputs()
    masses = sorted({0., *(values[m]**2 for m in 'Me MM MTA MU MD MS MC MB MT MW MZ MH'.split())})
    if any(b-a <= 2.e-9 for a,b in zip(masses,masses[1:])):
        raise ValueError('Overlapping shell windows')
    source = Path('MG/vendor/CutTools/src/cts/cts_loopfunctions.f90').read_text()
    start = source.index('  subroutine get_mp_bloop')

    def restore(match):
        q = match[1]
        return '\n'.join([match[0]]+[
            f'    if (abs({q}-{m}_16)<1.e-9_16) {q}=real({m}_8,16)' for m in masses])

    code, count = re.subn(r'call contr\(.*?,(k\d+)\)', restore, source[start:])
    if count != 10:
        raise ValueError('Unexpected invariant evaluation')
    Path('shell.f90').write_text(source[:start]+code)
    inc = Path('MG/vendor/CutTools/includects').resolve()
    subprocess.run([compiler, '-fPIC', '-O2', '-I'+str(inc), '-c', 'shell.f90'], check=True)


def link_shell(name, folder):
    lines = Path(name+'.build').read_text().splitlines()
    command, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    build_shell(command[0])
    command.insert(command.index('-lcts'), str(Path('shell.o').resolve()))
    for phase in (False,True):
        if phase:
            for unit in ('CT_interface', 'loop_matrix', 'mp_compute_loop_coefs'):
                command[command.index(unit+'.o')] = unit+'_phase.o'
        command[command.index('check' if not phase else 'check_shell')] = (
            'check_phase_shell' if phase else 'check_shell')
        subprocess.run(command, cwd=folder, check=True)


def compile_probe(name, process):
    parent, label, sector = decode(name)
    spinavg, nhel, _ = FAMILIES[parent]
    log = Path(name+'.log').read_text()
    if sector == 'QCD':
        expected = ('1', '1')
    elif parent in ('w','t'):
        expected = ('10' if label[0] in 'eml' else '18', '1')
    elif label in QUARKS:
        expected = ('27' if parent == 'h' else '26', '4')
    else:
        expected = ('13' if parent == 'h' else '14', '2')
    counts = re.findall(r'1 Born, (\S+) loops, (\d+) R2, 0 UV', log)
    if counts != [expected]:
        raise ValueError('Unexpected loop content for '+name)
    folder, = Path(name, 'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    order = 'QED' if sector=='EW' else 'QCD'
    denom = spinavg*(3 if parent == 't' else 1)
    if (f'Process: {process} [ virt = {order} ]' not in source
            or not re.search(r'DATA IDEN/\s*'+str(denom)+'/', source)
            or not re.search(r'NCOMB\s*=\s*'+str(nhel)+r'\b', source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES', source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE/'decay.f').read_text().replace('@NHEL@', str(nhel))
    driver = driver.replace('@BOOST@', '.TRUE.' if parent=='t' else '.FALSE.')
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver.replace('@PREFIX@', prefix))
    with Path(name+'.build').open('w') as log:
        for cwd, target in ((Path(name, 'Source'), 'libmodel'), (folder, 'check')):
            subprocess.run(['make', '-j1', target], cwd=cwd, check=True, stdout=log,
                           stderr=subprocess.STDOUT)
    neutral.vacuum.phase_probe(name, folder)
    link_shell(name,folder)
    return folder


def scan(name, masses, folder, scale, mode, phase, native=False):
    raw = Path(('' if native else 'shell-')+f'{name}-{scale}-{mode}'+('-phase' if phase else '')+'.raw')
    params = physical.inputs()
    params.update(lamWS=0., aS=float(neutral.on_shell.weak.model['GG'])**2/(4*pi))
    params['MU_R'] *= scale
    params['0'] = 0.
    expected = [params[m] for m in (*masses,'MZ','MW','MH','MU_R')]
    if folder:
        card = Path(name, 'Cards/MadLoopParams.dat')
        text = card.read_text()
        for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                               UseLoopFilter='.FALSE.', WriteOutFilters='.FALSE.',
                               CTModeInit=1, ImprovePSPoint=1, CTModeRun=mode, UseQPIntegrandForCutTools='.TRUE.').items():
            text, count = re.subn(r'(?m)^#'+key+'\n.*$', '#'+key+'\n'+str(value), text)
            if count != 1:
                raise ValueError(key)
        card.write_text(text)
        card = Path(name, 'Cards/param_card.dat')
        del params['0']
        text = re.sub(r'(?m)# aS \(Note:.*$', '# aS', card.read_text())
        card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+', r'\g<1>0.0',
                               physical.set_card(text, params)))
        data = ''.join(f'{c}\n' for c in ANGLES)
        with raw.open('w') as log:
            exe = './check_phase' if phase else './check'
            if not native:
                exe += '_shell'
            subprocess.run([exe], cwd=folder, input=data, text=True, check=True,
                           stdout=log, stderr=subprocess.STDOUT)
    text = raw.read_text()
    for key, expected_value in [('MLReductionLib', 1), ('CTModeRun', mode),
                                ('UseLoopFilter', 'F'), ('UseQPIntegrandForCutTools', 'T'),
                                ('HelicityFilterLevel', 0), ('ImprovePSPoint', 1)]:
        if not re.search(r'(?m)^ +> '+key+r'\s*=\s*'+str(expected_value)+r'\s*$', text):
            raise ValueError('Unexpected '+key+' in '+str(raw))
    lines = text.splitlines()
    record, = [r for r in lines if r.startswith('INPUT')]
    if list(map(float, record.split()[1:])) != expected:
        raise ValueError('Unexpected masses or scale in '+str(raw))
    parent, label, sector = decode(name)
    spinavg, nhel, factors = FAMILIES[parent]
    if label == 'T':
        factors = (1,2,1)
    tables = {}
    for line in lines:
        if not line.startswith(('ALL ', 'FIXED ')):
            continue
        marker, *values, status = line.split()
        if status != '120' or not all(map(isfinite, map(float, values))):
            raise ValueError('Failed reduction in '+str(raw))
        if marker == 'ALL':
            angle = float(values[0])
            if angle in tables:
                raise ValueError('Repeated angle')
            rows = tables[angle] = {}
            key = ()
        else:
            key = tuple(int(x)*i for x,i in zip(values[:3],factors))
        if key in rows:
            raise ValueError('Repeated spin')
        born, value, pole, double = map(float, values[-4:])
        rows[key] = (born, double, pole, value)
    if set(tables) != set(ANGLES):
        raise ValueError('Missing angles')
    for rows in tables.values():
        spins = {2: (-2,0,2), 1: (-1,1)}
        expected = set(product(*(spins[i] for i in factors)))
        if parent == 'h':
            expected = set(product((0,), spins[1], spins[1]))
        if set(rows) != expected | {()} or len(rows) != nhel+1 or rows[()][0] <= 0:
            raise ValueError('Missing helicities')
        for spins, avg in zip(zip(*(v for k,v in rows.items() if k)), rows[()]):
            if abs(fsum(spins)/spinavg-avg)>1.e-10*rows[()][0]:
                raise ValueError('Inconsistent spin sum in '+str(raw))
    return tables


def compare(name, masses, folder, averaged, helicity, native=False):
    import decay_shifts as shifts
    parent, label, sector = decode(name)
    spinavg, nhel, _ = FAMILIES[parent]
    p = physical.inputs()
    p['0'] = 0.
    M, m, n = (p[k] for k in masses)
    base = {}
    norms = dict(angular=0., scale=0., pole=0., reversal=0., spin=0.)
    for scale in (1,2):
        probes = {(mode, phase): scan(name, masses, folder, scale, mode, phase, native)
                  for mode, phase in product((4,5), (False,True))}
        if parent=='h':
            correction = shifts.scalar(label, sector, scale)
        if parent in ('h','z'):
            soft = shifts.soft_pair(label,sector,M)
        else:
            correction = shifts.charged(label, sector, scale)
            soft = shifts.soft_charged(label,sector,M,m,n)
        for angle in ANGLES:
            rows = probes[4,False][angle]
            norm = rows[()][0]
            results = {}
            for spin in sorted(rows):
                B, D, P, V = rows[spin]
                BI, DI, PI, VI = probes[4,True][angle][spin]
                if B != BI:
                    raise ValueError('Projection changed the Born square')
                if parent=='z':
                    tree, correction = shifts.vector(label,sector,scale,spin,angle)
                    norms['angular'] = max(norms['angular'], abs(B-tree)/norm)
                dP, dV = [2*B*x for x in correction]
                result = (B,D,P,V,dP,dV,P+dP,V+dV,VI,PI)
                if not all(map(isfinite,result)):
                    raise ValueError('Nonfinite shifts in '+name)
                results[spin] = result
                key = (angle, spin)
                if scale == 1:
                    base[key] = result
                else:
                    old = base[key]
                    errs = [abs(result[i]-old[i]) for i in (0,2,6,9)]
                    for k, j in [(3,2),(7,6),(8,9)]:
                        errs.append(abs(result[k]-old[k]-log(4)*old[j]))
                    norms['scale'] = max(norms['scale'], max(errs)/norm)
                norms['pole'] = max(norms['pole'], abs(complex(P+dP,PI)-B*soft)/norm,
                                    abs(D)/norm, abs(DI)/norm)
                for phase in (False, True):
                    raw = [probes[k,phase][angle][spin] for k in (4,5)]
                    norms['reversal'] = max(norms['reversal'], max(
                        abs(a-b) for a,b in zip(*raw))/norm)
                if not spin and angle == ANGLES[0]:
                    first = result
                if parent=='h':
                    colors = 3 if label in QUARKS else 1
                    tree = colors*(m/float(shifts.weak.vev))**2*(M*M-4*m*m)
                    expected = 2*tree if not spin else tree*(spin[1] == spin[2])
                    norms['angular'] = max(norms['angular'], abs(B-expected)/norm)
                if not spin and parent in ('w','t'):
                    tree = shifts.charged_tree(label,M,m,n)
                    norms['angular'] = max(norms['angular'], abs(B-tree)/norm)
                if not spin:
                    norms['angular'] = max(norms['angular'], max(
                        abs(a-b) for a,b in zip(first,result))/norm)
                writer = helicity if spin else averaged
                writer.writerow([label,sector,M,m,n,p['MU_R']*scale,angle,*spin,*result])
            for fixed, avg in zip(zip(*(v for k,v in results.items() if k)), results[()]):
                norms['spin'] = max(norms['spin'], abs(fsum(fixed)/spinavg-avg)/norm)
    print(name, norms, flush=True)
    return norms

def run(parent, reuse, replay):
    reports = []
    native_reports = []
    with ExitStack() as stack:
        outputs = {}
        for native in (False,True):
            prefix = ('native-' if native else '')+parent
            writers = []
            for resolved in (False,True):
                path = prefix+('-helicity.csv' if resolved else '-averaged.csv')
                f = stack.enter_context(open(path,'w'))
                writer = csv.writer(f, lineterminator='\n')
                writer.writerow(('channel sector m1 m2 m3 mu cosine '+
                    ('h1 h2 h3 ' if resolved else '')+
                    'born double_pole bare_pole bare_finite ct_pole ct_finite '
                    'single_pole finite imaginary imag_single_pole').split())
                writers.append(writer)
            outputs[native] = writers
        for name, process, masses in cases(parent):
            if not (reuse or replay):
                export(name,process)
            folder = None if replay else compile_probe(name,process)
            for native in (True,False):
                report = compare(name,masses,folder,*outputs[native],native)
                (native_reports if native else reports).append(report)
    if not reports or max(max(d.values()) for d in reports) > 1.e-10:
        raise ValueError('Check controls for '+parent)
    print(parent,'maximum control residuals native / restored',
          max(max(d.values()) for d in native_reports),
          max(max(d.values()) for d in reports),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    parser.add_argument('--parents', choices=list(FAMILIES), nargs='+', default=list(FAMILIES))
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='rebuild generated probes')
    group.add_argument('--replay',action='store_true',help='repeat checks from raw logs')
    args = parser.parse_args()
    if not (args.reuse or args.replay):
        prepare(args.mg,args.ufo)
    for parent in args.parents:
        run(parent,args.reuse,args.replay)


if __name__ == '__main__':
    main()
