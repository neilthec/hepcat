"""One process export per weak representation, with all flavor masses."""
from contextlib import ExitStack
import csv
from itertools import product
from math import fsum,isfinite
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
for folder in ('neutral-boson-madloop','quark-pair-madloop','charged-pair-full-madloop'):
    sys.path.insert(0,str(HERE.parent/folder))
from scattering import POINTS,SPINS,mass
from capture import compile_both
from currents import portal,physical,decays,generate_log,GS,MASS,weak,shifts
from pair_terms import amplitude

LABELS = dict(nu='ve ve~',lepton='e- e+',up='t t~',down='b b~')
FIELDS = dict(nu=('ne','nm','nl'),lepton='eml',up='uct',down='dsb')


def points(field):
    return ((400,.3),*POINTS[1:]) if field=='t' else POINTS


def sectors(slot):
    return ('ew','qcd') if slot in ('up','down') else ('ew',)


def export(process,slot,model='FullDecays-full'):
    initial = ' '.join(process).lower()
    orders = 'QED QCD' if len(sectors(slot))>1 else 'QED'
    name = process+slot
    physical.pair.generate(name,['import model '+model,
        f'generate {initial} > {LABELS[slot]} QED=2 QCD=0 [virt={orders}]'])
    print('Generated',name,flush=True)


def matching_card(slot,field):
    # Use each mass once with its own Yukawa input. The incident
    # bosons carry no flavor. Put the desired pair in the exported slot.
    beam = field if slot=='nu' else ('n'+field if slot=='lepton' else 'ne')
    return portal.parameters(slot if slot in ('up','down') else '',beam,field,1)


def initial_states(process):
    return len(SPINS[process[0]])*len(SPINS[process[1]])


def compile_probe(process,slot,counts):
    n = initial_states(process)
    return compile_orders(process+slot,counts,' '.join(process).lower(),
                          LABELS[slot],n,4*n,slot=='nu')


def compile_orders(name,counts,initial,final,iden,combinations,neutrino=False):
    if 'Contributing diagrams generated: '+counts not in Path(name+'.log').read_text():
        raise ValueError('Unexpected MadLoop content in '+name)
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if (f'Process: {initial} > {final} ' not in source
            or not re.search(r'DATA IDEN/\s*'+str(iden)+'/',source)
            or not re.search(r'NCOMB\s*=\s*'+str(combinations)+r'\b',source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE/'virtual.f').read_text().replace('@PREFIX@',prefix)
    driver = driver.replace('@NCOMB@',str(combinations))
    driver = driver.replace('@NEUTRINO@','.TRUE.' if neutrino else '.FALSE.')
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    compile_both(name,folder,prefix,driver=driver)
    return folder


def read(process,slot,field,folder):
    name = process+slot
    path = Path(process+'-'+field+'.raw')
    cfg = matching_card(slot,field)
    target = 0. if slot=='nu' else physical.inputs()[MASS[field]]
    expected = [*mass(process),target,target,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    if slot=='nu':
        final = [(-1,),(1,)]
    else:
        final = [(-1,1)]*2
    wanted = set(product(*(SPINS[s] for s in process),*final))
    return read_orders(name,folder,path,cfg,points(field),expected,wanted,len(sectors(slot)))


def read_orders(name,folder,path,cfg,grid,expected,wanted,count,allow_double=False):
    if folder:
        generate_log(name,folder,cfg,4,False,'dual_shell',path,grid=grid)
    text = path.read_text()
    for k,v in [('MLReductionLib',1),('CTModeRun',4),('ImprovePSPoint',1),
                ('HelicityFilterLevel',0),('UseLoopFilter','F'),('UseQPIntegrandForCutTools','T')]:
        if not re.search(r'(?m)^ +> '+k+r'\s*=\s*'+str(v)+r'\s*$',text):
            raise ValueError('Unexpected '+k+' in '+str(path))
    if 'is unstable' in text:
        raise ValueError('Unstable reduction in '+str(path))
    lines = text.splitlines()
    record, = [r for r in lines if r.startswith('INPUT')]
    actual = list(map(float,record.split()[1:]))
    if actual[:-1]!=expected or abs(actual[-1]-GS)>1.e-14:
        raise ValueError('Wrong masses or scale in '+str(path))
    tables = {}
    for line in lines:
        if line.startswith('POINT '):
            point = tuple(map(float,line.split()[1:]))
            if point in tables:
                raise ValueError('Repeated point')
            table = tables[point] = {}
        elif line.startswith('FIXED '):
            _,*data,status = line.split()
            if status!='120' or not all(map(isfinite,map(float,data))):
                raise ValueError('Failed reduction in '+str(path))
            spin = tuple(map(int,data[:4]))
            if spin in table:
                raise ValueError('Repeated spin')
            born,finite,pole,double,B,*values = map(float,data[4:])
            if (len(values)!=3*count or B!=born
                    or (not allow_double and (double or any(values[2::3])))
                    or abs(double-fsum(values[2::3]))>1.e-11
                    or abs(finite-fsum(values[::3]))+abs(pole-fsum(values[1::3]))>1.e-11):
                raise ValueError('Unrecognized order sum '+str(path))
        elif line.startswith('PHASE '):
            imag = [float(t) for t in line.split()[1:]]
            if len(imag)!=3*count or (not allow_double and any(imag[2::3])) or not all(map(isfinite,imag)):
                raise ValueError('Unrecognized complex part '+str(path))
            table[spin] = (born,*[complex(a,b) for a,b in zip(values,imag)])
    if set(tables)!=set(grid) or any(set(t)!=wanted for t in tables.values()):
        raise ValueError('Incomplete scan '+str(path))
    return tables


def combine(process,slot,field,folder,scheme='physical'):
    raw = read(process,slot,field,folder)
    n = initial_states(process)
    colors = 3 if slot in ('up','down') else 1
    tables = {}
    for point,rows in raw.items():
        for i,sector in enumerate(sectors(slot)):
            E,c = point
            soft = 0 if slot=='nu' else shifts.soft_pair(field,sector.upper(),E)
            out = {}
            born_error = pole_error = 0.
            for spin,record in rows.items():
                b,d = amplitude(process,field,E,c,spin,sector,scheme)
                B = record[0]
                born_error = max(born_error,abs(B-float(colors*b*b)))
                re,pole = record[1+3*i:3+3*i]
                ct = d*(2*colors*b)
                dp,dv = complex(ct.uv+ct.ir),complex(ct.finite)
                P,F = pole+dp,re+dv
                pole_error = max(pole_error,abs(P-B*soft))
                h,k,a,z = spin
                out[(2*h,2*k,a,z)] = (B,P.real,P.imag,F.real,F.imag,
                                      pole.real,pole.imag,re.real,re.imag,dp.real,dv.real,dv.imag)
            avg = [fsum(v)/n for v in zip(*out.values())]
            control = born_error/avg[0],pole_error/avg[0]
            tables[sector,E,c] = out,avg,control
    return tables



def run(args,slots,processes,counts,prefix=''):
    if not (args.replay or args.reuse):
        decays.prepare(args.mg.resolve(),args.ufo.resolve())
    with ExitStack() as stack:
        def writer(label,header):
            f = stack.enter_context(open(label+'.csv','w'))
            w = csv.writer(f,lineterminator='\n')
            w.writerow(header)
            return w
        key = 'process field energy cosine mu'.split()
        fixed = key+'h1 h2 h3 h4'.split()
        values = 'born ir_re ir_im re im'.split()
        outputs = {}
        for order in sorted({order for slot in slots for order in sectors(slot)}):
            label = prefix or order
            outputs[order] = (writer(label+'-averaged',key+values),
                writer(label+'-helicity',fixed+values),
                writer(label+'-subtractions',fixed+'bare_pole_re bare_pole_im bare_re bare_im ct_pole ct_re phase'.split()),
                writer(label+'-checks',key+['tree','pole']))
        for process,slot in product(processes,slots):
            folder = None
            if not args.replay:
                if not args.reuse:
                    export(process,slot)
                folder = compile_probe(process,slot,counts[process+slot])
            for field in FIELDS[slot]:
                for (order,E,c),(out,avg,control) in combine(process,slot,field,folder).items():
                    if not all(map(isfinite,avg)) or max(control)>1.e-9:
                        raise ValueError('Tree or soft test failed '+str((process,field,E,control)))
                    a,h,shifts,checks = outputs[order]
                    meta = [process,field,E,c,physical.inputs()['MZ']]
                    a.writerow([*meta,*avg[:5]])
                    checks.writerow([*meta,*control])
                    for pol,row in out.items():
                        h.writerow([*meta,*pol,*row[:5]])
                        shifts.writerow([*meta,*pol,*row[5:]])
                    print(process,field,order,E,'Born, pole',*control,flush=True)
