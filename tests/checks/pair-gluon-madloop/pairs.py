#!/usr/bin/env python3
"""MadLoop gluon correction to lepton pair annihilation into quark pairs."""
import argparse
from contextlib import ExitStack
import csv
from itertools import product
from math import acosh, fsum, isfinite, log, pi, tanh
from pathlib import Path
import re
import shlex
import struct
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'charged-decay-madloop'))
import decays

physical = decays.physical
GS = float(decays.neutral.on_shell.weak.model['GG'])
MASS = {i:m for i,(_,_,m) in decays.FIELDS.items()}
MASS['t'] = 'MT'
GRID = [(500.,.4),(800.,-.27)]
GROUPS = {'b':'dsb','t':'uct'}


NEUTRINOS = {'ne':'ve','nm':'vm','nl':'vt'}


def project_name(slot,beam):
    return (beam if beam in NEUTRINOS else 'pair')+'_'+slot


def incoming(beam):
    if beam in NEUTRINOS:
        field = NEUTRINOS[beam]
        return f'{field} {field}~'
    return 'e- e+'


def projects(neutrinos):
    for beam,slot in product(NEUTRINOS if neutrinos else ('e',),GROUPS):
        yield slot,beam


def generate(mg, ufo, neutrinos):
    physical.pair.four.prepare(mg.resolve(),ufo.resolve())
    for slot,beam in projects(neutrinos):
        physical.pair.generate(project_name(slot,beam), ['import model loop_qcd_qed_sm-full',
            f'generate {incoming(beam)} > {slot} {slot}~ QED=2 QCD=0 [virt=QCD]'])


def typed_replay(name,folder):
    """Link a separate generated replay, retaining the original and invariant-only runs."""
    src = Path(name,'Source/MODEL/model_functions.f')
    text = src.read_text()
    start = text.index('COMPLEX*32 FUNCTION MP_REGLOG(ARG_IN)')
    stop = text.index('COMPLEX*32 FUNCTION MP_REGLOGP(ARG_IN)',start)
    body = text[start:stop]
    old = 'ARG=CMPLX(REAL(ARG,KIND=16),0.0E0_16)'
    if body.count(old)!=1:
        raise ValueError('Check precision of the current generated MP_REGLOG')
    body = body.replace(old,old[:-1]+',KIND=16)')
    target = Path(name+'-kind.f').resolve()
    target.write_text(text[:start]+body+text[stop:])
    lines = Path(name+'.build').read_text().splitlines()
    cmd, = [shlex.split(line) for line in lines if '-o check check_sa.o ' in line]
    obj = target.with_suffix('.o')
    subprocess.run([cmd[0],'-fPIC','-ffixed-line-length-132','-c',str(target),'-o',str(obj)],
                   cwd=src.parent,check=True)
    cmd.insert(cmd.index('-lmodel'),str(obj))
    cmd.insert(cmd.index('-lcts'),str(Path('shell.o').resolve()))
    for phase in (False,True):
        if phase:
            for unit in ('CT_interface','loop_matrix','mp_compute_loop_coefs'):
                cmd[cmd.index(unit+'.o')] = unit+'_phase.o'
        cmd[cmd.index('-o')+1] = 'check_phase_typed' if phase else 'check_typed'
        subprocess.run(cmd,cwd=folder,check=True)


def compile_probe(slot,beam):
    name = project_name(slot,beam)
    log = Path(name+'.log').read_text()
    counts = ('1 Born, 1 loops, 1 R2, 4 UV' if beam in NEUTRINOS
              else '4 Born, 4 loops, 4 R2, 20 UV')
    if 'Contributing diagrams generated: '+counts not in log:
        raise ValueError('Unexpected MadLoop content in '+name)
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if (f'Process: {incoming(beam)} > {slot} {slot}~ ' not in source
            or not re.search(r'DATA IDEN/\s*4/',source)
            or not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE/'pairs.f').read_text().replace('@PREFIX@',prefix)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    decays.neutral.vacuum.phase_probe(name,folder)
    decays.link_shell(name,folder)
    typed_replay(name,folder)
    return folder


def card_values(slot, lepton, quark, scale):
    values = physical.inputs()
    values.update(lamWS=0.,aS=GS**2/(4*pi))
    # QCD sees no flavors outside the two external pairs. Give both
    # pole and Yukawa inputs the exact mass of the requested flavor.
    if lepton not in NEUTRINOS:
        values['Me'] = values['yme'] = values[MASS[lepton]]
    values[MASS[slot]] = values['ym'+slot] = values[MASS[quark]]
    values['MU_R'] *= scale
    return values


def generate_log(name,folder,p,mode,phase,variant,raw,grid=GRID):
    card = Path(name,'Cards/MadLoopParams.dat')
    text = card.read_text()
    for k,v in dict(MLReductionLib=1,HelicityFilterLevel=0,
                    UseLoopFilter='.FALSE.',WriteOutFilters='.FALSE.',
                    CTModeInit=1,ImprovePSPoint=1,CTModeRun=mode,
                    UseQPIntegrandForCutTools='.TRUE.').items():
        text,count = re.subn(r'(?m)^#'+k+'\n.*$','#'+k+'\n'+str(v),text)
        if count != 1:
            raise ValueError(k)
    card.write_text(text)
    card = card.with_name('param_card.dat')
    text = re.sub(r'(?m)# aS \(Note:.*$','# aS',card.read_text())
    card.write_text(re.sub(r'(?m)^(DECAY +\d+ +)\S+',r'\g<1>0.0',physical.set_card(text,p)))
    data = ''.join(f'{E} {z}\n' for E,z in grid)
    exe = './check'+('_phase' if phase else '')+('' if variant=='native' else '_'+variant)
    with raw.open('w') as log:
        subprocess.run([exe],cwd=folder,input=data,text=True,check=True,
                       stdout=log,stderr=subprocess.STDOUT)


def scan(slot,folder,l,q,scale,mode,phase,variant):
    raw = Path(('' if variant=='native' else variant+'-')+f'{l}{q}-{scale}-{mode}'+('-phase' if phase else '')+'.raw')
    p = card_values(slot,l,q,scale)
    if folder:
        generate_log(project_name(slot,l),folder,p,mode,phase,variant,raw)
    text = raw.read_text()
    for key, value in [('MLReductionLib',1),('CTModeRun',mode),('UseLoopFilter','F'),
                       ('UseQPIntegrandForCutTools','T'),('HelicityFilterLevel',0),
                       ('ImprovePSPoint',1)]:
        if not re.search(r'(?m)^ +> '+key+r'\s*=\s*'+str(value)+r'\s*$', text):
            raise ValueError('Unexpected '+key+' in '+str(raw))
    lines = text.splitlines()
    record, = [r for r in lines if r.startswith('INPUT')]
    actual = list(map(float,record.split()[1:]))
    expected = [p[k] for k in ['Me','Me',MASS[slot],MASS[slot],'MZ','MW','MH','MU_R']]
    if l in NEUTRINOS:
        expected[:2] = [0.,0.]
    if actual[:-1] != expected or abs(actual[-1]-GS)>1.e-14:
        raise ValueError('Inputs differ in '+str(raw))
    tables = {}
    for line in lines:
        if not line.startswith(('ALL ','FIXED ')):
            continue
        marker,*values,status = line.split()
        if status!='120' or not all(map(isfinite,map(float,values))):
            raise ValueError('Failed reduction in '+str(raw))
        if marker=='ALL':
            point = tuple(map(float,values[:2]))
            if point in tables:
                raise ValueError('Repeated point')
            rows = tables[point] = {}
            key = ()
        else:
            key = tuple(map(int,values[:4]))
        if key in rows:
            raise ValueError('Repeated spin')
        born,value,pole,double = map(float,values[-4:])
        rows[key] = (born,pole,value,double)
    if set(tables) != set(GRID):
        raise ValueError('Missing grid point')
    for rows in tables.values():
        if set(rows)!= set(product((-1,1),repeat=4))|{()} or rows[()][0]<=0:
            raise ValueError('Missing spin projections')
        for fixed,avg in zip(zip(*(v for k,v in rows.items() if k)),rows[()]):
            if abs(fsum(fixed)/4-avg)>1.e-10*rows[()][0]:
                raise ValueError('Inconsistent spin sum')
        if l in NEUTRINOS:
            # The full UFO exports four initial spin pairs. Check every
            # inactive projection before removing the fictitious average.
            for h in list(rows):
                if h and h[:2]!=(-1,1):
                    if max(map(abs,rows.pop(h)))>1.e-26*rows[()][0]:
                        raise ValueError('Nonzero sterile beam in '+str(raw))
            rows[()] = tuple(4*a for a in rows[()])
    return tables


def channel(slot,folder,l,q,variant,averaged,helicity):
    base = {}
    controls = dict(order=0.,pole=0.,scale=0.)
    for scale in (1,2):
        probes = {(mode,phase):scan(slot,folder,l,q,scale,mode,phase,variant)
                  for mode,phase in product((4,5),(False,True))}
        p = card_values(slot,l,q,scale)
        for point in GRID:
            energy,cosine = point
            mass = p[MASS[slot]]
            chi = acosh(energy**2/(2*mass**2)-1)
            soft = GS**2/(3*pi**2)*((chi-1j*pi)/tanh(chi)-1)
            rows = probes[4,False][point]
            norm = rows[()][0]
            for spin in sorted(rows):
                B,P,V,D = rows[spin]
                BI,PI,VI,DI = probes[4,True][point][spin]
                if BI!=B:
                    raise ValueError('Changing phase changed Born')
                controls['pole'] = max(controls['pole'],abs(complex(P,PI)-B*soft)/norm,
                                       abs(D)/norm,abs(DI)/norm)
                for phase in (False,True):
                    pair = [probes[mode,phase][point][spin] for mode in (4,5)]
                    controls['order'] = max(controls['order'],max(
                        abs(a-b) for a,b in zip(*pair))/norm)
                row = (B,P,PI,V,VI)
                key = point,spin
                if scale==1:
                    base[key] = row
                else:
                    expected = [*base[key][:3],
                                base[key][3]+log(4)*base[key][1],
                                base[key][4]+log(4)*base[key][2]]
                    controls['scale'] = max(controls['scale'],max(
                        abs(a-b) for a,b in zip(row,expected))/norm)
                writer = helicity if spin else averaged
                writer.writerow([l,q,energy,cosine,p['MU_R'],*spin,*row])
    return controls


def run(replay,rebuild,neutrinos):
    prefix = 'neutrino-' if neutrinos else ''
    reports = {s:[] for s in ('native','shell','typed')}
    with ExitStack() as stack:
        writers = {}
        for variant in reports:
            files = writers[variant] = []
            for fixed in (False,True):
                filename = prefix+('' if variant=='typed' else variant+'-')+('helicity' if fixed else 'averaged')+'.csv'
                out = csv.writer(stack.enter_context(open(filename,'w')),lineterminator='\n')
                out.writerow(('lepton quark energy cosine mu '+('h1 h2 h3 h4 ' if fixed else '')
                              +'born ir_re ir_im re im').split())
                files.append(out)
        for slot,beam in projects(neutrinos):
            if replay:
                folder = None
            elif rebuild:
                folder = compile_probe(slot,beam)
            else:
                folder, = Path(project_name(slot,beam),'SubProcesses').glob('P*_*')
            for l,q in product((beam,) if neutrinos else 'eml',GROUPS[slot]):
                for variant in reports:
                    results = channel(slot,folder,l,q,variant,*writers[variant])
                    reports[variant].append(results)
                    print(l+q,variant,results,flush=True)
    for variant,group in reports.items():
        if len(group)!=18:
            raise ValueError('Incomplete coverage')
        worst = {k:max(v[k] for v in group) for k in group[0]}
        print(variant,worst)
        if variant=='typed' and max(worst.values())>1.e-9:
            raise ValueError('Control discrepancy')


def diagnostics(neutrinos):
    prefix = 'neutrino-' if neutrinos else ''
    nspin = 4 if neutrinos else 16
    def read(name):
        with open(prefix+name+'.csv') as inp:
            return list(csv.DictReader(inp))

    keys = 'lepton quark energy cosine mu'.split()
    slots = [(),('h1','h2','h3','h4')]
    fields = 'born ir_re ir_im re im'.split()
    original = read('averaged')
    norms = {tuple(row[k] for k in keys):float(row['born']) for row in original}
    if len(norms)!=72:
        raise ValueError('Expected 72 averaged points')
    stats = dict.fromkeys('native_minus_shell shell_minus_typed native_minus_typed'.split())
    results = {k:dict.fromkeys(stats,0.) for k in norms}
    precision = {}
    for name,spins in zip(('averaged','helicity'),slots):
        inputs = [read(p+name) for p in ('native-','shell-','')]
        if any(len(rows)!=len(norms)*(nspin if spins else 1) for rows in inputs):
            raise ValueError('Missing diagnostic rows')
        for rows in zip(*inputs):
            if any(len({r[k] for r in rows})!=1 for k in [*keys,*spins]):
                raise ValueError('Mismatched diagnostic points')
            native,shell,typed = rows
            key = tuple(typed[k] for k in keys)
            result = results[key]
            for label,(first,second) in zip(stats,[(native,shell),(shell,typed),(native,typed)]):
                result[label] = max(result[label],max(
                    abs(float(first[f])-float(second[f])) for f in fields)/norms[key])
            # At opposite incoming helicities the scalar exchange vanishes.
            # Select one unsuppressed vector projection to isolate the pair
            # of external-leg logarithms without a Yukawa renormalization.
            if spins and tuple(int(typed[s]) for s in spins)==(-1,1,-1,1):
                r = (physical.inputs()[MASS[key[1]]]/float(key[4]))**2
                rounded, = struct.unpack('f',struct.pack('f',r))
                predicted = GS**2/(2*pi*pi)*log(rounded/r)
                measured = (float(shell['re'])-float(typed['re']))/float(typed['born'])
                precision[key] = (predicted,measured,measured-predicted)
    if precision.keys()!=norms.keys() or max(abs(r[2]) for r in precision.values())>1.e-13:
        raise ValueError('Generated logarithm precision control')
    with open(prefix+'diagnostics.csv','w') as file:
        writer = csv.writer(file,lineterminator='\n')
        writer.writerow([*keys,*stats,'predicted_shift','observed_shift','residual'])
        for k,values in results.items():
            writer.writerow([*k,*values.values(),*precision[k]])
    for field in stats:
        print(field,max(d[field] for d in results.values()))
    print('single precision test',max(abs(r[2]) for r in precision.values()))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    parser.add_argument('--neutrinos',action='store_true',help='use all three neutrino beams')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='reuse compiled projections')
    group.add_argument('--replay',action='store_true',help='repeat checks from raw logs')
    args = parser.parse_args()
    rebuild = not (args.replay or args.reuse)
    if rebuild:
        generate(args.mg,args.ufo,args.neutrinos)
    run(args.replay,rebuild,args.neutrinos)
    diagnostics(args.neutrinos)
