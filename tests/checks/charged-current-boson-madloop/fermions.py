#!/usr/bin/env python3
"""Independent MadLoop amplitudes for charged bosons to fermion pairs."""
from contextlib import ExitStack
import csv
from itertools import product
from math import fsum,isfinite
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from variation import UP,DOWN,variation,kinematics,channel,soft,STATES,data
import virtual
from scattering import arguments


PROCESSES = ('W+A','W+Z','W+h','W-A','W-Z','W-h','W+W-')
SLOTS = ('nu','lepton','up','down')


def sectors(process):
    return SLOTS if process=='W+W-' else ('nu','up')


def fields(process,slot):
    for q in virtual.FIELDS[slot]:
        yield q.capitalize() if process[1]=='-' else q


def points(process,field):
    return virtual.points(field if process=='W+W-' else '')


def process_name(process,slot):
    return process.replace('+','p').replace('-','m')+slot


def particles(process,slot):
    labels = ('w+ w-' if process=='W+W-' else 'w'+process[1]+' '+process[2].lower())
    if process=='W+W-':
        return labels,virtual.LABELS[slot]
    if process[1]=='+':
        return labels,'ve e+' if slot=='nu' else 't b~'
    return labels,'ve~ e-' if slot=='nu' else 't~ b'


def export(process,slot,model='FullDecays-full'):
    initial,final = particles(process,slot)
    orders = 'QED QCD' if slot in ('up','down') else 'QED'
    virtual.physical.pair.generate(process_name(process,slot),['import model '+model,
        f'generate {initial} > {final} QED=2 QCD=0 [virt={orders}]'])


def initial_count(process):
    return 3*len(STATES[channel(process,'ne')[0][1]])


def compile_probe(process,slot,counts):
    n = initial_count(process)
    return virtual.compile_orders(process_name(process,slot),counts,*particles(process,slot),
                                  n,4*n,process=='W+W-' and slot=='nu')


def read(process,slot,field,folder):
    name = process_name(process,slot)
    path = Path(process+'-'+field+'.raw')
    cfg = virtual.matching_card(slot,field.lower())
    p,a,b,sign = channel(process,field)
    targets = [0. if f.startswith('n') else virtual.physical.inputs()[virtual.MASS[f]]
               for f in (a,b)]
    if sign<0:
        targets.reverse()
    masses = dict(A=0.,h=cfg['MH'],W=cfg['MW'],Z=cfg['MZ'])
    expected = [*(masses[k] for k in p),*targets,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    final = [(-1,),(1,)] if process=='W+W-' and slot=='nu' else [(-1,1)]*2
    wanted = set(product(*(STATES[s] for s in p),*final))
    grid = points(process,field)
    return virtual.read_orders(name,folder,path,cfg,grid,expected,wanted,len(virtual.sectors(slot)))


def combine(process,slot,field,folder,scheme='physical'):
    raw = read(process,slot,field,folder)
    colors = 3 if slot in ('up','down') else 1
    tables = {}
    for point,rows in raw.items():
        for i,sector in enumerate(virtual.sectors(slot)):
            E,c = point
            out = {}
            born_error = pole_error = sterile = 0.
            for spin,record in rows.items():
                if slot=='nu' and spin[2]!=(1 if process[1]=='-' else -1):
                    sterile = max(sterile,max(map(abs,record)))
                    continue
                b,d = variation(process,field,E,c,spin,sector,scheme)
                B = record[0]
                born_error = max(born_error,abs(B-float(colors*b*b)))
                value,pole = record[1+3*i:3+3*i]
                ct = d*(2*colors*b)
                dp,dv = complex(ct.uv+ct.ir),complex(ct.finite)
                P,F = pole+dp,value+dv
                pole_error = max(pole_error,abs(P-B*soft(process,field,E,c,sector)))
                h,k,a,z = spin
                out[(2*h,2*k,a,z)] = (B,P.real,P.imag,F.real,F.imag,
                                      pole.real,pole.imag,value.real,value.imag,
                                      dp.real,dv.real,dv.imag)
            avg = [fsum(v)/initial_count(process) for v in zip(*out.values())]
            control = born_error/avg[0],pole_error/avg[0],sterile/avg[0]
            tables[sector,E,c] = out,avg,control
    return tables


def diagnostic():
    # Reuse the original generated loops for the pole choices.
    with open('top.csv','w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('process field energy cosine mu h1 h2 h3 h4 raw_im linear_im complex_im physical_im'.split())
        for name,field,slot in ([(p,'T' if p[1]=='-' else 't','up') for p in PROCESSES]
                                +[('W+W-','b','down')]):
            raw,linear,full,primary = [combine(name,slot,field,None,scheme)
                                   for scheme in ('raw','linear','complex','physical')]
            for key,(rows,avg,status) in primary.items():
                order,E,c = key
                if order!='ew':
                    continue
                for spin,v in rows.items():
                    r = raw[key][0][spin]
                    a = linear[key][0][spin]
                    b = full[key][0][spin]
                    if r[:4]!=v[:4] or a[:4]!=v[:4] or b[:4]!=v[:4]:
                        raise ValueError('Inconsistent top scheme conversion')
                    w.writerow([name,field,E,c,virtual.physical.inputs()['MZ'],*spin,r[4],a[4],b[4],v[4]])



def phase_check():
    from spincheck import comparison
    keys = 'process field energy cosine mu sector'.split()
    with comparison(keys,'born ir_re ir_im re im'.split()) as check:
        for name in PROCESSES:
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
        values = 'born ir_re ir_im re im'.split()
        outputs = {}
        for order in ('ew','qcd'):
            label = order
            outputs[order] = (writer(label+'-averaged',key+values),
                writer(label+'-helicity',fixed+values),
                writer(label+'-subtractions',fixed+'bare_pole_re bare_pole_im bare_re bare_im ct_pole ct_re phase'.split()),
                writer(label+'-checks',key+['tree','pole','sterile']))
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
                    a.writerow([*meta,*avg[:5]])
                    checks.writerow([*meta,*control])
                    for pol,row in out.items():
                        h.writerow([*meta,*pol,*row[:5]])
                        shifts.writerow([*meta,*pol,*row[5:]])
                    print(process,field,order,E,'Born, pole',*control,flush=True)


COUNTS = {
    'WpAnu': '3 Born, 269 loops, 57 R2, 0 UV',
    'WpAup': '4 Born, 488 loops, 77 R2, 0 UV',
    'WpZnu': '4 Born, 321 loops, 61 R2, 0 UV',
    'WpZup': '4 Born, 533 loops, 77 R2, 0 UV',
    'Wphnu': '3 Born, 306 loops, 59 R2, 0 UV',
    'Wphup': '4 Born, 536 loops, 80 R2, 0 UV',
    'WmAnu': '3 Born, 269 loops, 57 R2, 0 UV',
    'WmAup': '4 Born, 488 loops, 77 R2, 0 UV',
    'WmZnu': '4 Born, 321 loops, 61 R2, 0 UV',
    'WmZup': '4 Born, 533 loops, 77 R2, 0 UV',
    'Wmhnu': '3 Born, 306 loops, 59 R2, 0 UV',
    'Wmhup': '4 Born, 536 loops, 80 R2, 0 UV',
    'WpWmnu': '2 Born, 184(+2) loops, 43 R2, 0 UV',
    'WpWmlepton': '4 Born, 551(+3) loops, 102 R2, 0 UV',
    'WpWmup': '6 Born, 875(+3) loops, 134 R2, 0 UV',
    'WpWmdown': '6 Born, 875(+3) loops, 134 R2, 0 UV',
}


if __name__=='__main__':
    run(arguments(__doc__))
    diagnostic()
    phase_check()
