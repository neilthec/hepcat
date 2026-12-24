#!/usr/bin/env python3
"""Direct MadLoop checks with a boson and a fermion in each physical state."""
import argparse
from itertools import product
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
    from interference import project
    process,anti,slot=TASKS[index]
    colors=1 if slot=='lepton' else 3
    n=2*len(v.SPINS[process[0]])
    tables=scan(index,folder,field,scale,grid)
    allowed=set(product(v.SPINS[process[0]],(-1,1),v.SPINS[process[1]],(-1,1)))
    return project(tables,grid,(process,field),colors,n,allowed,
                   lambda e,c,h: variations(process,field,e,c,h,scale))


def run(index,args):
    from interference import write
    process,anti,slot=TASKS[index]
    name='compton'+str(index)
    folder=None if args.replay else (next(Path(name,'SubProcesses').glob('P*_*'))
        if args.reuse else compile_probe(index))
    fields=((process,f.upper() if anti else f) for f in v.FIELDS[slot])
    write(index,fields,lambda f,scale: combine(index,folder,f,scale),v.physical.inputs()['MZ'])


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
