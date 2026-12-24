#!/usr/bin/env python3
"""Independent massive four-quark virtual amplitudes from MadLoop."""
import argparse
from contextlib import ExitStack
import csv
from itertools import combinations, permutations, product
from math import fsum, isfinite, log, pi
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'charged-pair-full-madloop'))
from currents import GRID,physical,decays,portal,GS,MASS,generate_log
from quark_terms import BETA,prediction,shifts_for,state
from capture import compile_both

GENERATIONS = ('ud','cs','tb')
SLOTS = dict(neutral=('ut','ub','dt','db'),elastic=('tt','bb'),
             partners=('tb',),charged=('udtb',))
ORDERS = ('EW6','EW4GG2','EW2GG4','GG6')


def channels(slot, inverse=False):
    if slot in ('tt','bb'):
        for a in ('uct' if slot=='tt' else 'dsb'):
            yield a,a
        return
    if slot=='bt':
        yield from (pair[::-1] for pair in GENERATIONS)
        return
    if slot=='tb':
        yield from GENERATIONS
        return
    if slot in ('udtb','dubt'):
        yield from permutations('uct' if slot=='udtb' else 'dsb',2)
        return
    i,j = 'ud'.index(slot[0]),'tb'.index(slot[1])
    for first,last in combinations(GENERATIONS[::-1] if inverse else GENERATIONS,2):
        yield first[i],last[j]


def parameters(beam,field,scale):
    p = physical.inputs()
    p.update(lamWS=0.,aS=GS**2/(4*pi))
    p['MU_R'] *= scale
    first, = [g for g in GENERATIONS if beam in g]
    last, = [g for g in GENERATIONS if field in g]
    if first==last:
        first,middle = [g for g in GENERATIONS if g!=last]
    else:
        middle, = [g for g in GENERATIONS if g not in (first,last)]
    original = p.copy()
    for old,new in zip('udcstb',first+middle+last):
        p[MASS[old]] = p[portal.YUK[old]] = original[MASS[new]]
    return p


def export(name,model='FullDecays-full'):
    i,j = name[0],name[-1]
    process = (f"{i} {name[1]}~ > {name[2]} {j}~" if len(name)==4
               else f"{i} {i}~ > {j} {j}~")
    physical.pair.generate(name,['import model '+model,
        f'generate {process} QED=2 QCD=2 [virt=QED QCD]'])
    print('Generated',name,flush=True)


COUNTS = dict(ut=(5,'611(+3)',121),ub=(7,'787(+3)',154),dt=(7,'787(+3)',155),
              db=(5,'611(+3)',120),tt=(10,'1150(+6)',244),bb=(10,'1150(+6)',240),
              tb=(7,'787(+3)',155),bt=(7,'787(+3)',155),udtb=(2,'248',34),dubt=(2,'248',34))


def compile_probe(name,slot=None,process=None,symmetry=1,colors=9,expected=None):
    born,loops,rational = expected or COUNTS[slot or name]
    counts = f'{born} Born, {loops} loops, {rational} R2, 0 UV'
    if 'Contributing diagrams generated: '+counts not in Path(name+'.log').read_text():
        raise ValueError('Unexpected MadLoop content in '+name)
    folder, = Path(name,'SubProcesses').glob('P*_*')
    source = (folder/'loop_matrix.f').read_text()
    if process and f'Process: {process} ' not in source:
        raise ValueError('Unexpected physical ordering in '+name)
    if (not re.search(rf'DATA IDEN/\s*{4*colors*symmetry}/',source)
            or not re.search(r'NCOMB\s*=\s*16\b',source)):
        raise ValueError('Unexpected process or spin count in '+name)
    prefix = re.search(r'SUBROUTINE (ML5_\d+_)SLOOPMATRIX_THRES',source)[1]
    module = Path('MG/vendor/CutTools/includects/avh_olo_forcuttools.mod').resolve()
    link = folder/module.name
    if not link.exists():
        link.symlink_to(module)
    driver = (HERE/'quarks.f').read_text().replace('@PREFIX@',prefix)
    (folder/'check_sa.o').unlink(missing_ok=True)
    (folder/'check_sa.f').write_text(driver)
    with Path(name+'.build').open('w') as log:
        for cwd,target in ((Path(name,'Source'),'libmodel'),(folder,'check')):
            subprocess.run(['make','-j1',target],cwd=cwd,check=True,stdout=log,
                           stderr=subprocess.STDOUT)
    dual=None
    if symmetry!=1 or colors!=9:
        # The extra imaginary projection is captured before averaging.
        # Apply the initial colors and any identical-pair divisor.
        dual=(HERE/'complex.f').read_text().replace('@PREFIX@',prefix)
        for count in (4,1):
            dual=dual.replace(f'/{count*9}.0E0_16',f'/{count*colors*symmetry}.0E0_16')
    compile_both(name,folder,prefix,dual)
    return folder


def read(raw,group,beam,field,scale,split,mode=4,check=True,request=None):
    cfg = parameters(beam,field,scale) if request is None else request['parameters']
    text = raw.read_text()
    for k,v in [('MLReductionLib',1),('CTModeRun',mode),('ImprovePSPoint',1),
                ('HelicityFilterLevel',0),('UseLoopFilter','F'),('UseQPIntegrandForCutTools','T')]:
        if not re.search(r'(?m)^ +> '+k+r'\s*=\s*'+str(v)+r'\s*$',text):
            raise ValueError('Unexpected '+k+' in '+str(raw))
    if any('is unstable' in line and (check or '##W03 WARNING Contribution' not in line)
           for line in text.splitlines()):
        raise ValueError('Unstable reduction in '+str(raw))
    lines = text.splitlines()
    record, = [r for r in lines if r.startswith('INPUT')]
    actual = list(map(float,record.split()[1:]))
    model = physical.inputs()
    if request is None:
        labels = (beam,field)*2 if group=="transfer" else state(beam,field,group)
    else:
        labels = request['labels']
    masses = [0. if x.startswith('n') else model[MASS[x]] for x in labels]
    expected = [*masses,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    if actual[:-1]!=expected or abs(actual[-1]-GS)>1.e-14:
        raise ValueError('Wrong masses or scale in '+str(raw))
    ns,nt = (1,2) if group=='charged' else (3,4)
    if request is not None:
        ns,nt=request['orders']
    tables,phase = {},{}
    def ordered(data):
        if len(data)!=3*nt or not all(map(isfinite,data)) or any(data[2::3]):
            raise ValueError('Unexpected order count, nonfinite or double pole '+str(raw))
        return (*data,*([0.]*(3*(4-nt))))
    for line in lines:
        if line.startswith('PHASE '):
            phase[point][key] = ordered(list(map(float,line.split()[1:])))
            continue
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
            phase[point] = {}
            key = ()
            headers = 2
        else:
            key = tuple(map(int,values[:4]))
            headers = 4
        if key in rows:
            raise ValueError('Repeated spin')
        totals = list(map(float,values[headers:headers+4]))
        data = list(map(float,values[headers+4:]))
        B = (*data[:ns],*([0.]*(3-ns)))
        F = ordered(data[ns:])
        groups = (B,F[0::3],F[1::3],F[2::3])
        err = max(abs(fsum(order)-total) for order,total in zip(groups,totals))
        if err>1.e-11*sum(rows[()][:3] if key else B):
            raise ValueError('Bad order sum '+str(raw))
        rows[key] = (*B,*F)
    if set(tables)!=set(GRID):
        raise ValueError('Missing grid point')
    for point,rows in tables.items():
        if set(rows)!=set(product((-1,1),repeat=4))|{()} or sum(rows[()][:3])<=0:
            raise ValueError('Missing spin projections')
        for table in ([rows] if split else [rows,phase[point]]):
            if set(table)!=set(rows):
                raise ValueError('Incomplete projection')
            for fixed,avg in zip(zip(*(v for k,v in table.items() if k)),table[()]):
                if abs(fsum(fixed)/4-avg)>1.e-10*sum(rows[()][:3]):
                    raise ValueError('Inconsistent spin sum in '+str(raw))
    return tables,phase


def scan(group,name,folder,beam,field,scale,variant):
    cfg = parameters(beam,field,scale)
    args = group,beam,field,scale
    raw = Path(f'{group}-{beam}-{field}-{scale}-{variant}.raw')
    if folder:
        probe = 'dual_shell' if variant=='shell' else 'dual'
        generate_log(name,folder,cfg,4,False,probe,raw)
    if raw.is_file():
        return read(raw,*args,False)
    # The first two slots were scanned before combining the two
    # projections. Preserve their original, separately generated logs.
    if name not in ('ut','ub'):
        raise FileNotFoundError(raw)
    real,imag = [read(Path(f'{beam}-{field}-{scale}-{variant}-{j}.raw'),*args,True)[0]
                 for j in (0,1)]
    phases = {}
    for point,rows in imag.items():
        phases[point] = {}
        for h,t in rows.items():
            if t[:3]!=real[point][h][:3]:
                raise ValueError('Imaginary probe changed Born square')
            phases[point][h] = t[3:]
    return real,phases


def combine(group,name,folder,beam,field,scale,variant):
    real,imag = scan(group,name,folder,beam,field,scale,variant)
    cfg = parameters(beam,field,scale)
    missing = fsum(cfg[MASS[q]]**2 for q in 'udcs')
    tables = {}
    for point in GRID:
        re,im = real[point],imag[point]
        norm = sum(re[()][:3])
        out = {}
        worst = tree_error = 0.
        for spin in sorted(re):
            if not spin:
                continue
            values,raw = [],[]
            born,ct = shifts_for(group,beam,field,*point,spin,scale,missing)
            tree_error = max(tree_error,max(abs(9*r-t) for r,t in zip(re[spin][:3],born))/norm)
            soft_poles = prediction(group,beam,field,*point,spin)
            for i,((p,v,phase,rational),expected) in enumerate(zip(ct,soft_poles)):
                j = 3*i
                F,P = (9*x for x in re[spin][3+j:5+j])
                FI,PI = (9*x for x in im[spin][j:j+2])
                values.extend((P+p,PI,F+v+rational,FI+phase))
                raw.extend((P,PI,F,FI,p,v,phase,rational))
                worst = max(worst,abs(complex(P+p,PI)-expected)/norm)
            out[spin] = [9*x for x in re[spin][:3]]+values+raw
        out[()] = [fsum(column)/36 for column in zip(*out.values())]
        tables[point] = out,worst,tree_error
    return tables


def columns(names):
    return [order+'_'+suffix for order in ORDERS for suffix in names.split()]


def scale_error(row,base):
    residual = [abs(x-y) for x,y in zip(row[:3],base[:3])]
    for i in range(4):
        start = 3+4*i
        p,q,r,t = base[start:start+4]
        beta = 0. if i<2 else (i-1)*float(BETA)*base[i-1]
        expected = p,q,r+(p+beta)*log(4),t+q*log(4)
        residual.extend(abs(x-y) for x,y in zip(row[start:start+4],expected))
    return max(residual)


def run(group,args):
    prefix = '' if group=='neutral' else group+'-'
    key = 'beam field energy cosine mu'.split()
    fixed = key+'h1 h2 h3 h4'.split()
    result = 'born_ew born_mixed born_gg'.split()+columns('ir_re ir_im re im')
    with ExitStack() as stack:
        def writer(stem,header):
            f = stack.enter_context(open(prefix+stem+'.csv','w'))
            w = csv.writer(f,lineterminator='\n')
            w.writerow(header)
            return w
        helicity = writer('helicity',fixed+result)
        average = writer('averaged',key+result)
        shifts = writer('subtractions',fixed+columns(
            'bare_pole_re bare_pole_im bare_re bare_im ct_pole ct_re phase rational'))
        checks = writer('checks',key+['tree','pole','scale'])
        if group=='neutral':
            diagnostics = writer('native',fixed+result)
            native_status = writer('native-checks',key+['pole','residual'])
        for name in SLOTS[group]:
            folder = None
            if not args.replay:
                if not args.reuse:
                    export(name)
                folder = compile_probe(name)
            for beam,field in channels(name,args.inverse):
                base = {}
                worst = [0.,0.,0.]
                for scale in (1,2):
                    mu = physical.inputs()['MZ']*scale
                    primary = combine(group,name,folder,beam,field,scale,'shell')
                    extra = (combine(group,name,folder,beam,field,scale,'native')
                             if name in ('ut','ub') else None)
                    for point,(rows,pole,tree) in primary.items():
                        head = [beam,field,*point,mu]
                        norm = sum(rows[()][:3])
                        scale_residual = native_residual = 0.
                        for h,row in rows.items():
                            values = row[:19]
                            if not all(map(isfinite,row)):
                                raise ValueError('Nonfinite result')
                            if scale==1:
                                base[point,h] = values
                            else:
                                scale_residual = max(scale_residual,scale_error(values,base[point,h])/norm)
                            if h:
                                helicity.writerow([*head,*h,*values])
                                shifts.writerow([*head,*h,*row[19:]])
                            else:
                                average.writerow(head+values)
                            if extra:
                                native = extra[point][0][h][:19]
                                if h:
                                    diagnostics.writerow([*head,*h,*native])
                                native_residual = max(native_residual,
                                    max(abs(x-y) for x,y in zip(native,values))/norm)
                        if extra:
                            native_status.writerow(head+[extra[point][1],native_residual])
                        checks.writerow(head+[tree,pole,scale_residual])
                        worst = [max(x,y) for x,y in zip(worst,(tree,pole,scale_residual))]
                print(group,beam,field,'Born, pole, scale',worst,flush=True)
                if max(worst)>1.e-9:
                    raise ValueError('Failed kinematic or pole check')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    parser.add_argument('--group',choices=list(SLOTS),action='append')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--reuse',action='store_true',help='reuse generated projects')
    mode.add_argument('--replay',action='store_true',help='read raw records')
    parser.add_argument('--inverse',action='store_true',help='Use the inverse massive annihilation channels')
    args = parser.parse_args()
    if args.inverse:
        if 'elastic' in (args.group or ()):
            parser.error('Elastic annihilation already includes all beam orientations')
        SLOTS = dict(neutral=SLOTS['neutral'], partners=('bt',), charged=('dubt',))
    if not (args.replay or args.reuse):
        decays.prepare(args.mg.resolve(),args.ufo.resolve())
    for group in args.group or SLOTS:
        run(group,args)
