#!/usr/bin/env python3
"""Independent one-loop induced gg -> boson pairs with all six quark masses."""
import csv
from itertools import product
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'gluon-lepton-madloop'))
from fusion import arguments, compile_probe, event, inputs, run

SLOTS = {'AA':'a a','AZ':'a z','Ah':'a h','Zh':'z h','ZZ':'z z','W+W-':'w+ w-','hh':'h h'}
POINTS = ((300,.3),(500,-.4),(800,.27))


COUNTS = dict(AA=(36,6),AZ=(36,6),Ah=(36,0),Zh=(60,6),ZZ=(48,12),hh=(48,12))
COUNTS["W+W-"] = (42,15)
SPINS = {"a":(-1,1),"z":(-1,0,1),"w+":(-1,0,1),"w-":(-1,0,1),"h":(0,)}


def symmetry(name):
    a,b = SLOTS[name].split()
    return 2 if a==b else 1


def spins_for(name):
    return list(product((-1,1),(-1,1),*(SPINS[p] for p in SLOTS[name].split())))


def build(name):
    return compile_probe(name,SLOTS[name],COUNTS[name],
                         (HERE/'pair.f').read_text(),symmetry(name))


def check(name,folder,scale,energy,angle,mode,raw_csv,shell=False):
    p = inputs()
    masses = {'a':0.,'z':p['MZ'],'w+':p['MW'],'w-':p['MW'],'h':p['MH']}
    expected = [masses[k] for k in SLOTS[name].split()]
    rows,total = event(name,folder,scale,energy,angle,mode,raw_csv,
                       spins_for(name),expected,symmetry(name),2,shell)
    if name=='Ah' and max(row[-1] for row in rows)>2.e-30:
        raise ValueError('Charge-conjugation null test failed')
    return [*rows,total]


def matched(args):
    from matched import link
    with (open('averaged.csv','w') as avg,open('helicity.csv','w') as spins,
          open('coefficients.csv','w') as coeff):
        a,h,c = (csv.writer(f,lineterminator='\n') for f in (avg,spins,coeff))
        key = 'pair energy cosine mu '
        a.writerow((key+'square').split())
        h.writerow((key+'h1 h2 h3 h4 square').split())
        c.writerow((key+'mode h1 h2 h3 h4 re im single_re single_im double_re '
                        'double_im square single_square double_square').split())
        for name in SLOTS:
            folder = None
            if not args.replay:
                folder, = Path(name,'SubProcesses').glob('PV*')
                link(name,folder)
            for energy,angle in POINTS:
                rows = check(name,folder,1,energy,angle,4,c,True)
                h.writerows(rows[:-1])
                a.writerow(rows[-1])


if __name__=='__main__':
    args = arguments(__doc__)
    run(args,SLOTS,POINTS,'pair',build,check,lambda name:name=='Ah','native-')
    matched(args)
