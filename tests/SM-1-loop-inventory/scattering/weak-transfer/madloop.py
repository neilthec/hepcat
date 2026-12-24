#!/usr/bin/env python3
"""Direct independent MadLoop amplitudes at physical W transfer kinematics."""
import argparse
import csv
import math
from itertools import product
from pathlib import Path
import sys

from beams import TASKS,process,group,spins,initial

HERE=Path(__file__).resolve().parent
CHECKS=HERE.parents[2]/'checks'
sys.path.insert(0,str(CHECKS/'quark-pair-madloop'))
import quark_pairs as qp
from quark_pairs import decays,physical,generate_log,GRID
from terms import variations


def generate(index):
    name='weak'+str(index)
    legs=process(index)
    order='QED' if index<8 else 'QED QCD'
    physical.pair.generate(name,['import model FullDecays-full',
                                  f'generate {legs} QED=2 QCD=0 [virt={order}]'])
    print(index,legs,flush=True)



def config(legs,scale):
    a,b,c,d=[q.lower() for q in legs]
    kind=group(legs)
    if kind==2:
        parameters=qp.parameters(a,b,scale)
    else:
        parameters=qp.portal.parameters('lepton' if kind==0 else 'up',a,b,scale)
    return dict(parameters=parameters,orders=(1,1 if kind==0 else 2),labels=(a,b,c,d))


def scan(index,folder,legs,scale):
    name='weak'+str(index)
    req=config(legs,scale)
    def probe(mode):
        raw=Path(f'{name}-{legs[0]}-{legs[1]}-{scale}-{mode}.raw')
        if folder:
            generate_log(name,folder,req['parameters'],mode,False,'dual_shell',raw)
        pair=qp.read(raw,'charged',*legs[:2],scale,False,mode=mode,check=False,request=req)
        return pair,'is unstable' in raw.read_text()
    primary,retry=probe(4)
    if retry:
        second,_=probe(5)
        delta=max(abs(x-y)/primary[0][point][()][0] for left,right in zip(primary,second)
                  for point,rows in left.items() for h,row in rows.items()
                  for x,y in zip(row,right[point][h]))
        print(legs,scale,'W03 recheck modes 4 and 5, maximum scaled residual',delta,flush=True)
        if delta>1.e-12:
            raise ValueError('Inconsistent quadruple reductions for '+str(legs))
    return primary


def combine(index,folder,legs,scale,all_orders=False):
    re,im=scan(index,folder,legs,scale)
    colors=3**group(legs)
    allowed=set(spins(legs))
    for point in GRID:
        norm=re[point][()][0]
        rows={}
        for h in product((-1,1),repeat=4):
            real,imag=re[point][h],im[point][h]
            if h not in allowed:
                if max(map(abs,(*real,*imag)))>1.e-25*norm:
                    raise ValueError('Nonzero sterile state '+str((legs,h)))
                continue
            tree,local,poles=variations(legs,*point,h,scale)
            B=colors*real[0]
            if abs(tree-B)>1.e-10*norm or any(real[1:3]):
                raise ValueError('Born mismatch '+str((legs,h,tree,B,norm)))
            values=[]
            for i,((pole,finite),expected) in enumerate(zip(local,poles)):
                F=real[3+i*3]*colors+finite.real
                P=real[4+i*3]*colors+pole
                FI=imag[i*3]*colors+finite.imag
                PI=imag[1+i*3]*colors
                if abs(complex(P,PI)-expected)>1.e-9*norm:
                    raise ValueError('Pole mismatch '+str((legs,point,h,i,P,PI,expected,norm)))
                values.extend((P,PI,F,FI))
            if all_orders or group(legs)==2:
                row=[B,0.,0.,*values]+[0.]*8
            else:
                row=[B]+[math.fsum(x) for x in zip(values[:4],values[4:])]
            rows[h]=row
        rows[()]=[math.fsum(c)/(colors*initial(legs)) for c in zip(*rows.values())]
        yield point,rows


def compile_probe(index):
    family=index//8
    counts=((2,'150',30),(2,'174',32),(2,'248',34))[family]
    return qp.compile_probe('weak'+str(index),process=process(index),colors=3**family,expected=counts)


def run(index,args):
    name='weak'+str(index)
    family=index//8
    folder=None if args.replay else (next(Path(name,'SubProcesses').glob('P*_*'))
        if args.reuse else compile_probe(index))
    with Path(name+'.csv').open('w') as out:
        w=csv.writer(out,lineterminator='\n')
        key='beam field energy cosine mu h1 h2 h3 h4'.split()
        result=('born_ew born_mixed born_gg'.split()+qp.columns('ir_re ir_im re im')
                if family==2 else 'born ir_re ir_im re im'.split())
        w.writerow(key+result)
        for legs in TASKS[index]:
            base={}
            worst=0.
            for scale in (1,2):
                mu=physical.inputs()['MZ']*scale
                for point,rows in combine(index,folder,legs,scale):
                    norm=rows[()][0]
                    for h,row in rows.items():
                        if not all(map(math.isfinite,row)):
                            raise ValueError('Nonfinite result')
                        if scale==1:
                            base[point,h]=row
                        else:
                            b=base[point,h]
                            err=(qp.scale_error(row,b) if family==2 else
                                 max(abs(row[k]-b[k]-(math.log(4)*b[k-2] if k>2 else 0))
                                     for k in range(5)))
                            worst=max(worst,err/norm)
                        w.writerow([*legs[:2],*point,mu,*(h or ('',)*4),*row])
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
