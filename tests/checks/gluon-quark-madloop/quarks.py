#!/usr/bin/env python3
"""MadLoop tests of massive quark production with initial gluons."""
from contextlib import ExitStack
import csv
from itertools import product
from math import fsum,isfinite
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from operators import interference,poles,ONE
from variation import channel
import virtual
from scattering import arguments


PROCESSES = ('GA','W+G','W-G','GZ','Gh','GG')


def sectors(process):
    return ('up',) if process[0]=='W' else ('up','down')


def fields(process,slot):
    for q in virtual.FIELDS[slot]:
        yield q.upper() if process=='W-G' else q


def process_name(process,slot):
    return process.replace('+','p').replace('-','m')+slot


def particles(process,slot):
    if process[0]=='W':
        return ('w+ g','t b~') if process[1]=='+' else ('w- g','t~ b')
    return ' '.join(process).lower(),virtual.LABELS[slot]


def export(process,slot,model='FullDecays-full'):
    initial,final = particles(process,slot)
    q = process.count('G')
    virtual.physical.pair.generate(process_name(process,slot),['import model '+model,
        f'generate {initial} > {final} QED={2-q} QCD={q} [virt=QED QCD]'])


def initial_count(process):
    return len(ONE[process[0]])*len(ONE[process[-1]])


def compile_probe(process,slot,counts):
    n = initial_count(process)
    return virtual.compile_orders(process_name(process,slot),counts,*particles(process,slot),
                                  n*8**process.count('G'),4*n)


def read(process,slot,field,folder):
    name = process_name(process,slot)
    path = Path(process+'-'+field+'.raw')
    cfg = virtual.matching_card(slot,field.lower())
    if process[0]=='W':
        _,a,b,sign = channel(process,field)
        pair = (a,b) if sign>0 else (b,a)
    else:
        pair = (field,field)
    targets = [virtual.physical.inputs()[virtual.MASS[f]] for f in pair]
    mass = dict(A=0.,G=0.,h=cfg['MH'],W=cfg['MW'],Z=cfg['MZ'])
    expected = [mass[process[0]],mass[process[-1]],*targets,
                cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    wanted = set(product(ONE[process[0]],ONE[process[-1]],(-1,1),(-1,1)))
    grid = virtual.points(field if process[0]!='W' else '')
    missing = sum(cfg[virtual.MASS[f]]**2 for f in 'udcs')
    return virtual.read_orders(name,folder,path,cfg,grid,expected,wanted,2,True),missing


def combine(process,slot,field,folder,scheme='physical'):
    raw,missing = read(process,slot,field,folder)
    colors = 8**process.count('G')
    tables = {}
    for point,rows in raw.items():
        for i,sector in enumerate(('ew','qcd')):
            E,c = point
            out = {}
            errors = [0.]*4
            for spin,record in rows.items():
                coeff,b2,ct,rational,ward = interference(process,field,E,c,spin,sector,scheme,missing)
                B = record[0]*colors
                values = record[1+3*i:4+3*i]
                value,pole,double = [complex(x.real*colors,x.imag) for x in values]
                dp,dv = complex(ct.uv+ct.ir),complex(ct.finite)
                P,F = pole+dp,value+dv+rational
                d,p = poles(process,field,E,c,coeff,sector)
                tests = [abs(B-b2),abs(double-d),abs(P-p),abs(ward)]
                errors = [max(x,y) for x,y in zip(errors,tests)]
                h,k,a,z = spin
                out[(2*h,2*k,a,z)] = (B,double.real,double.imag,P.real,P.imag,F.real,F.imag,
                                      pole.real,pole.imag,value.real,value.imag,
                                      dp.real,dv.real,dv.imag,rational)
            avg = [fsum(v)/(initial_count(process)*colors) for v in zip(*out.values())]
            tables[sector,E,c] = out,avg,[x/(colors*avg[0]) for x in errors]
    return tables


def diagnostic():
    # Reuse the original generated loops for the pole choices.
    with open('top.csv','w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('process field energy cosine mu h1 h2 h3 h4 raw_im complex_im physical_im'.split())
        for name in PROCESSES:
            field = 'T' if name=='W-G' else 't'
            raw,full,primary = [combine(name,'up',field,None,scheme)
                                   for scheme in ('raw','complex','physical')]
            for key,(rows,avg,status) in primary.items():
                order,E,c = key
                if order!='ew':
                    continue
                for spin,v in rows.items():
                    r = raw[key][0][spin]
                    b = full[key][0][spin]
                    if r[:6]!=v[:6] or b[:6]!=v[:6]:
                        raise ValueError('Inconsistent top scheme conversion')
                    w.writerow([name,field,E,c,virtual.physical.inputs()['MZ'],*spin,r[6],b[6],v[6]])



def phase_check():
    from spincheck import comparison
    keys = 'process field energy cosine mu sector'.split()
    with comparison(keys,'born ir2_re ir2_im ir_re ir_im re im'.split()) as check:
        for name in ('W+G','W-G'):
            for slot in sectors(name):
                for field in fields(name,slot):
                    raw = combine(name,slot,field,None,'raw')
                    projected = combine(name,slot,field,None,'physical')
                    for (sector,energy,c),(rows,_,_) in projected.items():
                        meta = [name,field,energy,c,virtual.physical.inputs()['MZ'],sector]
                        check(meta,raw[sector,energy,c][0],rows)



def run(args):
    if not (args.replay or args.reuse):
        virtual.decays.prepare(args.mg.resolve(),args.ufo.resolve())
    with ExitStack() as stack:
        def writer(label,header):
            f = stack.enter_context(open(label+'.csv','w'))
            w = csv.writer(f,lineterminator='\n')
            w.writerow(header)
            return w
        key = 'process field energy cosine mu'.split()
        fixed = key+'h1 h2 h3 h4'.split()
        values = 'born ir2_re ir2_im ir_re ir_im re im'.split()
        outputs = {}
        for order in ('ew','qcd'):
            label = order
            outputs[order] = (writer(label+'-averaged',key+values),
                writer(label+'-helicity',fixed+values),
                writer(label+'-subtractions',fixed+'bare_pole_re bare_pole_im bare_re bare_im ct_pole ct_re phase rational'.split()),
                writer(label+'-checks',key+['tree','double','pole','ward']))
        for process,slot in ((p,s) for p in PROCESSES for s in sectors(p)):
            folder = None
            if not args.replay:
                if not args.reuse:
                    export(process,slot)
                folder = compile_probe(process,slot,COUNTS[process_name(process,slot)])
            for field in fields(process,slot):
                for (order,E,c),(out,avg,control) in combine(process,slot,field,folder).items():
                    if not all(map(isfinite,avg)) or max(control)>1.e-9:
                        raise ValueError('Tree or soft test failed '+str((process,field,E,control)))
                    a,h,shifts,checks = outputs[order]
                    meta = [process,field,E,c,virtual.physical.inputs()['MZ']]
                    a.writerow([*meta,*avg[:7]])
                    checks.writerow([*meta,*control])
                    for pol,row in out.items():
                        h.writerow([*meta,*pol,*row[:7]])
                        shifts.writerow([*meta,*pol,*row[7:]])
                    print(process,field,order,E,'Born, pole',*control,flush=True)


COUNTS = {
    'GAup': '2 Born, 127 loops, 30 R2, 0 UV',
    'GAdown': '2 Born, 127 loops, 30 R2, 0 UV',
    'WpGup': '2 Born, 157 loops, 24 R2, 0 UV',
    'WmGup': '2 Born, 157 loops, 24 R2, 0 UV',
    'GZup': '2 Born, 151 loops, 36 R2, 0 UV',
    'GZdown': '2 Born, 151 loops, 36 R2, 0 UV',
    'Ghup': '2 Born, 154 loops, 36 R2, 0 UV',
    'Ghdown': '2 Born, 154 loops, 36 R2, 0 UV',
    'GGup': '3 Born, 171 loops, 61 R2, 0 UV',
    'GGdown': '3 Born, 171 loops, 61 R2, 0 UV',
}


if __name__=='__main__':
    run(arguments(__doc__))
    diagnostic()
    phase_check()
