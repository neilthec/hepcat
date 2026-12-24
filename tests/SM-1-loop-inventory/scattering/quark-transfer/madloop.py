#!/usr/bin/env python3
"""Independent direct MadLoop projections for two massive fermion lines."""
import argparse
import csv
from math import fsum
import math
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
CHECKS=HERE.parents[2]/'checks'
sys.path.insert(0,str(CHECKS/'quark-pair-madloop'))
import quark_pairs as qp
from quark_pairs import decays, physical, GRID, generate_log


from channels import TASKS,channels
from terms import variations


def generate(index):
    slot,_,_,legs=TASKS[index]
    name='quark'+str(index)
    physical.pair.generate(name,['import model FullDecays-full',
                                  f'generate {legs} QED=2 QCD=2 [virt=QED QCD]'])
    print(index,slot,legs,flush=True)


def scan(index,folder,beam,field,scale):
    name='quark'+str(index)
    a,b=beam.lower(),field.lower()
    cfg=qp.parameters(a,b,scale)
    args='transfer',a,b,scale,False
    raw=Path(f'{name}-{a}-{b}-{scale}.raw')
    if folder:
        generate_log(name,folder,cfg,4,False,'dual_shell',raw)
    primary=qp.read(raw,*args,check=False)
    if 'is unstable' in raw.read_text():
        retry=raw.with_suffix('.mode5.raw')
        if folder:
            generate_log(name,folder,cfg,5,False,'dual_shell',retry)
        second=qp.read(retry,*args,mode=5,check=False)
        delta=max(abs(x-y)/sum(primary[0][point][()][:3]) for left,right in zip(primary,second)
                  for point,rows in left.items() for h,row in rows.items()
                  for x,y in zip(row,right[point][h]))
        print(raw,'W03 recheck modes 4 and 5, maximum scaled residual',delta,flush=True)
        if delta>1.e-12:
            raise ValueError('Inconsistent quadruple reductions in '+str(raw))
    if beam==field:
        # Remove the generated factor 1/2 identically in all orders.
        # The host integration alone applies the final-state symmetry.
        for table in primary:
            for rows in table.values():
                for h,row in rows.items():
                    rows[h]=tuple(2*x for x in row)
    return cfg,*primary


def combine(index,folder,beam,field,scale):
    cfg,real,imag=scan(index,folder,beam,field,scale)
    missing=fsum(cfg[qp.MASS[q]]**2 for q in 'udcs')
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
            born,ct,soft_poles = variations(beam,field,*point,spin,scale,missing)
            tree_error = max(tree_error,max(abs(9*r-t) for r,t in zip(re[spin][:3],born))/norm)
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


def run(index,args):
    name='quark'+str(index)
    slot,_,_,legs=TASKS[index]
    folder=None if args.replay else (next(Path(name,'SubProcesses').glob('P*_*'))
                     if args.reuse else qp.compile_probe(name,slot,legs,2 if slot[0]==slot[1] else 1))
    with Path(name+'.csv').open('w') as out,Path(name+'-ct.csv').open('w') as raw:
        w=csv.writer(out,lineterminator='\n')
        ct=csv.writer(raw,lineterminator='\n')
        key='beam field energy cosine mu h1 h2 h3 h4'.split()
        w.writerow(key+'born_ew born_mixed born_gg'.split()+qp.columns('ir_re ir_im re im'))
        ct.writerow(key+qp.columns('bare_pole_re bare_pole_im bare_re bare_im ct_pole ct_re phase rational'))
        for beam,field in channels(index):
            base={}
            worst=0.
            for scale in (1,2):
                mu=physical.inputs()['MZ']*scale
                result=combine(index,folder,beam,field,scale)
                for point,(rows,pole,tree) in result.items():
                    worst=max(worst,pole,tree)
                    norm=sum(rows[()][:3])
                    for h,row in rows.items():
                        if not all(map(math.isfinite,row)):
                            raise ValueError('Nonfinite result')
                        if scale==1:
                            base[point,h]=row[:19]
                        else:
                            worst=max(worst,qp.scale_error(row[:19],base[point,h])/norm)
                        labels=[beam,field,*point,mu,*(h or ('',)*4)]
                        w.writerow(labels+row[:19])
                        if h:
                            ct.writerow(labels+row[19:])
            print(index,beam,field,'largest tree, pole or scale residual',worst,flush=True)
            if worst>1.e-9:
                raise ValueError('Failed kinematic or pole check')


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
    indices=args.index or range(16)
    if not (args.generated or args.reuse or args.replay):
        decays.prepare(args.mg.resolve(),args.ufo.resolve())
        for i in indices:
            generate(i)
    if not args.generate_only:
        for i in indices:
            run(i,args)


if __name__=='__main__':
    main()
