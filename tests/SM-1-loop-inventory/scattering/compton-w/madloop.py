#!/usr/bin/env python3
"""Direct MadLoop checks with a boson and a fermion in each physical state."""
import argparse
from pathlib import Path
import sys

CHECKS=Path(__file__).resolve().parents[3]/'checks'
from order import TASKS,fields_w,initial,spins
sys.path.insert(0,str(CHECKS/'charged-current-boson-madloop'))
import fermions as cf
sys.path.append(str(Path(__file__).resolve().parent.parent/'compton'))

v=cf.virtual
decays=v.decays
GRID=((500,.4),(800,-.27))


def colored(index):
    return index%32>=16


def beams(index):
    a,f,b,g=TASKS[index][-1 if colored(index) else 0]
    def label(q):
        if q.lower()=='ne':
            return 've~' if q[0]=='N' else 've'
        if q.lower()=='e':
            return 'e+' if q=='E' else 'e-'
        return q.lower()+('~' if q.isupper() else '')
    return a.lower()+' '+label(f),b.lower()+' '+label(g)


def generate(index):
    p,q=beams(index)
    order='QED QCD' if colored(index) else 'QED'
    v.physical.pair.generate('compton'+str(index),['import model FullDecays-full',
        f'generate {p} > {q} QED=2 QCD=0 [virt={order}]'])
    print(index,p,q,flush=True)


def compile_probe(index):
    legs=TASKS[index][0]
    a,f,b,g=legs
    if a==b:
        p='W+W-'
        slot='nu' if f[0].lower()=='n' else 'lepton' if not colored(index) else (
             'up' if f.lower() in 'uct' else 'down')
    else:
        p=a+b if a[0]=='W' else ('W+' if b=='W-' else 'W-')+a
        slot='up' if colored(index) else 'nu'
    counts=cf.COUNTS[cf.process_name(p,slot)]
    iden=initial(legs,True)*(3 if colored(index) else 1)
    return v.compile_orders('compton'+str(index),counts,*beams(index),iden,len(set(spins(legs,True))))


def scan(index,folder,legs,scale,grid):
    f=legs[1].lower()
    slot=('up' if f in 'uct' else 'down') if colored(index) else (
          'nu' if f[0]=='n' else 'lepton')
    cfg=v.matching_card(slot,f)
    cfg['MU_R']*=scale
    fixed={'A':0.,'Z':cfg['MZ'],'W+':cfg['MW'],'W-':cfg['MW'],'h':cfg['MH']}
    def mass(q):
        if q in fixed:
            return fixed[q]
        return 0. if q[0].lower()=='n' else v.physical.inputs()[v.MASS[q.lower()]]
    expected=[*map(mass,legs),cfg['MZ'],cfg['MW'],cfg['MH'],cfg['MU_R']]
    name='compton'+str(index)
    raw=Path(f'{name}-{f}-{scale}.raw')
    return v.read_orders(name,folder,raw,cfg,grid,expected,set(spins(legs,True)),len(v.sectors(slot)))


def combine(index,folder,field,scale,grid=GRID):
    from terms import variations
    from interference import project
    legs,=[q for q in TASKS[index] if q[1]==field]
    colors=3 if colored(index) else 1
    tables=scan(index,folder,legs,scale,grid)
    return project(tables,grid,legs,colors,initial(legs),set(spins(legs)),
                   lambda e,c,h: variations(legs,e,c,h,scale))


def run(index,args):
    from interference import write
    name='compton'+str(index)
    folder=None if args.replay else (next(Path(name,'SubProcesses').glob('P*_*'))
        if args.reuse else compile_probe(index))
    write(index,fields_w(index),lambda f,scale: combine(index,folder,f,scale),v.physical.inputs()['MZ'])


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
