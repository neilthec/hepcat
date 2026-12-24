#!/usr/bin/env python3
"""Direct MadLoop checks with a boson and a fermion in each physical state."""
import argparse
import csv
from itertools import product
import math
from pathlib import Path
import sys

CHECKS=Path(__file__).resolve().parents[3]/'checks'
sys.path.insert(0,str(CHECKS/'neutral-charged-madloop'))
import charged_final as cf

v=cf.virtual
decays=v.decays
TASKS=list(product(('AA','AZ','Ah','ZA','ZZ','Zh','hA','hZ','hh'),(False,True),cf.SLOTS))
GRID=((500,.4),(800,-.27))


def beams(index):
    process,anti,slot=TASKS[index]
    label=v.LABELS[slot].split()[int(anti)]
    return tuple(x.lower()+' '+label for x in process)


def generate(index):
    p,q=beams(index)
    order='QED' if TASKS[index][2]=='lepton' else 'QED QCD'
    v.physical.pair.generate('compton'+str(index),['import model FullDecays-full',
        f'generate {p} > {q} QED=2 QCD=0 [virt={order}]'])
    print(index,p,q,flush=True)


def compile_probe(index):
    process,anti,slot=TASKS[index]
    name='compton'+str(index)
    counts=cf.COUNTS[(process if process in cf.PROCESSES else process[::-1])+slot]
    colors=1 if slot=='lepton' else 3
    initial=2*len(v.SPINS[process[0]])
    return v.compile_orders(name,counts,*beams(index),initial*colors,4*v.initial_states(process))


def scan(index,folder,field,scale,grid=GRID):
    process,anti,slot=TASKS[index]
    cfg=v.matching_card(slot,field.lower())
    cfg['MU_R']*=scale
    f=v.physical.inputs()[v.MASS[field.lower()]]
    a,b=v.mass(process)
    expected=[a,f,b,f,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    wanted=set(product(v.SPINS[process[0]],(-1,1),v.SPINS[process[1]],(-1,1)))
    name='compton'+str(index)
    raw=Path(f'{name}-{field}-{scale}.raw')
    tables=v.read_orders(name,folder,raw,cfg,grid,expected,wanted,len(v.sectors(slot)))
    return tables


def combine(index,folder,field,scale,grid=GRID):
    from terms import variations
    process,anti,slot=TASKS[index]
    colors=1 if slot=='lepton' else 3
    n=2*len(v.SPINS[process[0]])
    tables=scan(index,folder,field,scale,grid)
    for point in grid:
        cols={}
        norm=math.fsum(x[0] for x in tables[point].values())/n
        for spin,record in tables[point].items():
            B=record[0]
            b,local,expected=variations(process,field,*point,spin,scale)
            if abs(B-b)>1.e-10*norm:
                raise ValueError('Born mismatch '+str((process,field,point,spin,B,b,norm)))
            row=[B]
            for i,(pole,finite) in enumerate(local):
                if not i or colors==3:
                    F,P=record[1+i*3:3+i*3]
                    # The captured complex phase precedes the color average.
                    P=complex(P.real,P.imag/colors)+pole
                    F=complex(F.real,F.imag/colors)+finite
                    if abs(P-expected[i])>1.e-9*norm:
                        raise ValueError('Pole mismatch '+str((process,field,point,spin,i,P,expected[i],norm)))
                    row.extend([P.real,P.imag,F.real,F.imag])
                else:
                    row.extend([0.]*4)
            a,b,c,d=spin
            cols[2*a,b,2*c,d]=row
        cols[()]=[math.fsum(x)/n for x in zip(*cols.values())]
        yield point,cols


def run(index,args):
    process,anti,slot=TASKS[index]
    name='compton'+str(index)
    folder=None if args.replay else (next(Path(name,'SubProcesses').glob('P*_*'))
        if args.reuse else compile_probe(index))
    with Path(name+'.csv').open('w') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow('process field energy cosine mu h1 h2 h3 h4 born ew_ir_re ew_ir_im ew_re ew_im qcd_ir_re qcd_ir_im qcd_re qcd_im'.split())
        for f in v.FIELDS[slot]:
            field=f.upper() if anti else f
            base={}
            worst=0.
            for scale in (1,2):
                mu=v.physical.inputs()['MZ']*scale
                for point,rows in combine(index,folder,field,scale):
                    norm=rows[()][0]
                    for h,row in rows.items():
                        if not all(map(math.isfinite,row)):
                            raise ValueError('Nonfinite result')
                        if scale==1:
                            base[point,h]=row
                        else:
                            b=base[point,h]
                            err=max(abs(x-b[k]-(math.log(4)*b[k-2] if k in (3,4,7,8) else 0))
                                    for k,x in enumerate(row))
                            worst=max(worst,err/norm)
                        w.writerow([process,field,*point,mu,*(h or ('',)*4),*row])
            print(index,process,field,'scale residual',worst,flush=True)
            if worst>1.e-9:
                raise ValueError('Failed scale check')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mg',type=Path)
    p.add_argument('ufo',type=Path)
    p.add_argument('--index',type=int,choices=range(len(TASKS)),action='append')
    p.add_argument('--generate-only',action='store_true')
    p.add_argument('--generated',action='store_true')
    p.add_argument('--reuse',action='store_true')
    p.add_argument('--replay',action='store_true')
    args=p.parse_args()
    indices=args.index or range(len(TASKS))
    if not (args.generated or args.reuse or args.replay):
        decays.prepare(args.mg.resolve(),args.ufo.resolve())
        for i in indices:
            generate(i)
    if not args.generate_only:
        for i in indices:
            run(i,args)


if __name__=='__main__':
    main()
