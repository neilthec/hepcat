#!/usr/bin/env python3
"""Direct MadLoop checks with a quark pair annihilating to leptons."""
import argparse
import csv
import math
from itertools import product
from pathlib import Path
import sys

CHECKS=Path(__file__).resolve().parents[3]/'checks'
from order import TASKS,HEADER,GRID,spins
sys.path.insert(0,str(CHECKS/'neutrino-boson-madloop'))
import virtual as v
decays=v.decays


def beams(index):
    q='t' if index<2 else 'b'
    return q+' '+q+'~','ve ve~' if index%2 else 'e- e+'


def generate(index):
    p,q=beams(index)
    v.physical.pair.generate('ql'+str(index),['import model FullDecays-full',
        f'generate {p} > {q} QED=2 QCD=0 [virt=QED QCD]'])
    print(index,p,q,flush=True)


def compile_probe(index):
    stats=('1 Born, 134(+2) loops, 31 R2, 0 UV' if index%2 else
           f'4 Born, 447(+3) loops, {92-index//2} R2, 0 UV')
    return v.compile_orders('ql'+str(index),stats,*beams(index),36,16)


def scan(index,folder,legs,scale,grid):
    q,_,f,_=legs
    cfg=v.portal.parameters('up' if index<2 else 'down',f,q,scale)
    card=v.physical.inputs()
    a=card[v.MASS[q]]
    b=0. if f.startswith('n') else card[v.MASS[f]]
    expected=[a,a,b,b,cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    name='ql'+str(index)
    raw=Path(f'{name}-{q}-{f}-{scale}.raw')
    return v.read_orders(name,folder,raw,cfg,grid,expected,set(product((-1,1),repeat=4)),2)


def combine(index,folder,legs,scale,grid=GRID):
    from terms import variations
    allowed=set(spins(legs))
    raw=scan(index,folder,legs,scale,grid)
    for point in grid:
        norm=math.fsum(row[0] for row in raw[point].values())/4
        rows={}
        for h,data in raw[point].items():
            if h not in allowed:
                if max(map(abs,data))>1.e-25*norm:
                    raise ValueError('Nonzero sterile spin '+str((legs,h)))
                continue
            b,shifts,poles=variations(legs,*point,h,scale)
            B=data[0]
            if abs(B-b)>1.e-10*norm:
                raise ValueError('Born mismatch '+str((legs,point,h,B,b,norm)))
            row=[B]
            for j,(p,c) in enumerate(shifts):
                F,P=data[1+j*3:3+j*3]
                F=complex(F.real,F.imag/9)+c
                P=complex(P.real,P.imag/9)+p
                if abs(P-poles[j])>1.e-9*norm:
                    raise ValueError('Pole mismatch '+str((legs,point,h,j,P,poles[j],norm)))
                row.extend([P.real,P.imag,F.real,F.imag])
            rows[h]=row
        if not (set(rows)==allowed and norm>0):
            raise ValueError('Missing active helicities or Born norm')
        rows[()]=[math.fsum(col)/4 for col in zip(*rows.values())]
        yield point,rows


def run(index,args):
    name='ql'+str(index)
    folder=None if args.replay else (next(Path(name,'SubProcesses').glob('P*_*'))
        if args.reuse else compile_probe(index))
    with Path(name+'.csv').open('w') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(HEADER)
        for legs in TASKS[index]:
            base={}
            worst=0.
            for scale in (1,2):
                mu=v.physical.inputs()['MZ']*scale
                for point,rows in combine(index,folder,legs,scale):
                    for h,row in rows.items():
                        if not all(map(math.isfinite,row)):
                            raise ValueError('Nonfinite projection')
                        if scale==1:
                            base[point,h]=row
                        else:
                            prev=base[point,h]
                            err=max(abs(x-prev[k]-(math.log(4)*prev[k-2] if k in (3,4,7,8) else 0))
                                    for k,x in enumerate(row))
                            worst=max(worst,err/rows[()][0])
                        w.writerow([legs[0],legs[2],*point,mu,*(h or ('',)*4),*row])
            print(index,legs,'scale residual',worst,flush=True)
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
