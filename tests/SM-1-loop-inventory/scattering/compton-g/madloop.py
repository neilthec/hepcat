#!/usr/bin/env python3
"""Direct MadLoop checks with a boson and a fermion in each physical state."""
import argparse
import csv
import math
from pathlib import Path
import sys

CHECKS=Path(__file__).resolve().parents[3]/'checks'
from order import TASKS,labels,initial,spins,colors
sys.path.insert(0,str(CHECKS/'gluon-quark-madloop'))
import quarks as cf

v=cf.virtual
decays=v.decays
GRID=((500,.4),(800,-.27))


def beams(index):
    def label(q):
        if q.lower() in ('t','b'):
            return q.lower()+('~' if q.isupper() else '')
        return q.lower()
    a,f,b,g=map(label,TASKS[index][-1])
    return a+' '+f,b+' '+g


def generate(index):
    p,q=beams(index)
    count=TASKS[index][0].count('G')
    v.physical.pair.generate('gluon'+str(index),['import model FullDecays-full',
        f'generate {p} > {q} QED={2-count} QCD={count} [virt=QED QCD]'])
    print(index,p,q,flush=True)


def symmetry(legs):
    return 2 if legs[2:]==('G','G') else 1


def compile_probe(index):
    legs=TASKS[index][-1]
    key=''.join(q for q in legs if q not in ('t','b','T','B'))
    if 'W' in key:
        family,slot='W+G','up'
    else:
        family='G'+key.replace('G','',1)
        slot='up' if any(q.lower()=='t' for q in legs) else 'down'
    counts=cf.COUNTS[cf.process_name(family,slot)]
    iden=initial(legs)*colors(legs)*symmetry(legs)
    return v.compile_orders('gluon'+str(index),counts,*beams(index),iden,len(set(spins(legs))))


def scan(index,folder,legs,scale,grid):
    _,field=labels(legs)
    f=field.lower()
    cfg=v.matching_card('up' if f in 'uct' else 'down',f)
    cfg['MU_R']*=scale
    fixed={'A':0.,'G':0.,'Z':cfg['MZ'],'W+':cfg['MW'],'W-':cfg['MW'],'h':cfg['MH']}
    def mass(q):
        return fixed[q] if q in fixed else v.physical.inputs()[v.MASS[q.lower()]]
    expected=[*map(mass,legs),cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    name='gluon'+str(index)
    raw=Path(f'{name}-{f}-{scale}.raw')
    table=v.read_orders(name,folder,raw,cfg,grid,expected,set(spins(legs)),2,True)
    missing=math.fsum(cfg[v.MASS[q]]**2 for q in 'udcs')
    return table,missing


def combine(index,folder,legs,scale,grid=GRID):
    from terms import variations
    from order import annihilation
    factor=symmetry(legs)
    n=initial(legs)
    tables,missing=scan(index,folder,legs,scale,grid)
    for point,rows in tables.items():
        norm=math.fsum(x[0]*factor for x in rows.values())/n
        grid_rows,raw={},{}
        for h,record in rows.items():
            B=record[0]*factor
            b,local,poles,rational,ward=variations(legs,*point,h,scale,missing)
            if abs(B-b)>1.e-10*norm or ward>1.e-12*norm:
                raise ValueError('Tree or Ward mismatch '+str((legs,h,B,b,ward,norm)))
            values=[B]
            terms=[]
            for i,((shift,finite),(d,p)) in enumerate(zip(local,poles)):
                F0,P0,D=(complex(x.real*factor,x.imag/colors(legs)) for x in record[1+i*3:4+i*3])
                P,F=P0+shift,F0+finite+(rational if i else 0.)
                if max(abs(P-p),abs(D-d))>1.e-9*norm:
                    raise ValueError('Pole mismatch '+str((legs,point,h,i,D,d,P,p,norm)))
                values.extend((P.real,P.imag,F.real,F.imag))
                terms.extend((D.real,D.imag,P0.real,P0.imag,F0.real,F0.imag,shift,finite.real,finite.imag))
            values.extend((D.real,D.imag))
            terms.extend((rational,math.pi**2*D.real/6,math.pi**2*D.imag/6,ward))
            a,b,c,d=h
            spin=(a,b,2*c,2*d) if annihilation(legs) else (2*a,b,2*c,d)
            grid_rows[spin]=values
            raw[spin]=terms
        for table in (grid_rows,raw):
            table[()]=[math.fsum(x)/n for x in zip(*table.values())]
        yield point,grid_rows,raw


def scale_check(legs,base,row):
    from terms import A
    slope=7*float(A)*legs.count('G')*base[0]
    L=math.log(4.)
    expected=list(base)
    for i in (3,4,7,8):
        expected[i]+=L*base[i-2]
    for i in (5,6):
        expected[i]+=L*base[i+4]
        expected[i+2]+=L*L*base[i+4]/2
    expected[7]+=L*slope
    return max(abs(x-y) for x,y in zip(row,expected))


def run(index,args):
    name='gluon'+str(index)
    folder=None if args.replay else (next(Path(name,'SubProcesses').glob('P*_*'))
        if args.reuse else compile_probe(index))
    stem=Path('compton'+str(index))
    with stem.with_suffix('.csv').open('w') as out,Path(name+'-ct.csv').open('w') as ref:
        weights=csv.writer(out,lineterminator='\n')
        records=csv.writer(ref,lineterminator='\n')
        keys='process field energy cosine mu h1 h2 h3 h4'.split()
        weights.writerow(keys+'born ew_ir_re ew_ir_im ew_re ew_im qcd_ir_re qcd_ir_im qcd_re qcd_im qcd_double_re qcd_double_im'.split())
        components='double_re double_im ir_re ir_im re im ct_ir ct_re ct_im'.split()
        records.writerow(keys+[s+'_'+k for s in ('ew','qcd') for k in components]+
                         'rational pi2_double_re pi2_double_im gluon_ward'.split())
        for legs in TASKS[index]:
            base={}
            worst=0.
            for scale in (1,2):
                mu=v.physical.inputs()['MZ']*scale
                for point,rows,raw in combine(index,folder,legs,scale):
                    norm=rows[()][0]
                    for h,row in rows.items():
                        if not all(map(math.isfinite,(*row,*raw[h]))):
                            raise ValueError('Nonfinite result')
                        if scale==1:
                            base[point,h]=row
                        else:
                            err=scale_check(legs,base[point,h],row)/norm
                            if err>worst:
                                worst=err
                                example=(point,h,base[point,h],row)
                        key=[*labels(legs),*point,mu,*(h or ('',)*4)]
                        weights.writerow(key+row)
                        records.writerow(key+raw[h])
            print(index,legs,'scale residual',worst,flush=True)
            if worst>1.e-9:
                raise ValueError('Failed scale check '+str(example))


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
