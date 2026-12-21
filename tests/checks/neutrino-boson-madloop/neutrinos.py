#!/usr/bin/env python3
"""Independent neutral-boson checks with physical neutrino-pair helicities."""
import csv
from itertools import product
from math import fsum
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'neutral-boson-madloop'))
import scattering as fusion
from scattering import POINTS,SPINS
import virtual


INDUCED = dict(AA=(74,0,0),AZ=(86,2,4),Ah=(74,10,2),hh=(101,0,0))
TREES = dict(ZZnu='2 Born, 136(+4) loops, 12 R2, 0 UV',
             Zhnu='1 Born, 147(+2) loops, 25 R2, 0 UV')
NAMES = ('AA','AZ','Ah','hh')
SLOTS = {'ne':('ve','ME'),'nm':('vm','MM'),'nl':('vt','MTA')}


def final(field):
    name = SLOTS[field][0]
    return name+' '+name+'~'


def export(name,field):
    fusion.export(name+field,final(field),' '.join(name).lower(),'QED')


def build(name,field,counts):
    return fusion.compile_channel(name+field,final(field),counts,[SLOTS[field][1],'MW'])


def probe(name,field,folder,energy,angle,trace,typed=False):
    key = (name,field,energy,angle,fusion.inputs()['MZ'])
    spin = list(product(*(SPINS[p] for p in name),(-1,1),(-1,1)))
    count = virtual.initial_states(name)
    rows,total = fusion.read(name+field,folder,energy,angle,spin,count,1,
                             trace,key,[*fusion.mass(name),0.,0.],typed)
    return key,rows,total


def run(args):
    if not (args.replay or args.reuse):
        fusion.setup()
    with (open('induced-averaged.csv','w') as avg,open('induced-helicity.csv','w') as spin,
          open('induced-coefficients.csv','w') as coeff,open('induced-flows.csv','w') as trace,
          open('ordinary-flows.csv','w') as native):
        a,h,c,t = (csv.writer(f,lineterminator='\n') for f in (avg,spin,coeff,trace))
        key = 'process field energy cosine mu'.split()
        a.writerow(key+['square'])
        t.writerow(fusion.header(key))
        diagnostic = csv.writer(native,lineterminator='\n')
        diagnostic.writerow(fusion.header(key))
        key += 'h1 h2 h3 h4'.split()
        h.writerow(key+['square'])
        c.writerow(key+'re im pole_re pole_im double_re double_im square'.split())
        for name,field in product(NAMES,SLOTS):
            if not (args.replay or args.reuse):
                export(name,field)
            folder = None if args.replay else build(name,field,INDUCED[name])
            for E,z in POINTS:
                typed = INDUCED[name][2]!=0
                if typed:
                    probe(name,field,folder,E,z,diagnostic)
                k,rows,raw = probe(name,field,folder,E,z,t,typed)
                squares = []
                for (h1,h2,h3,h4),(value,pole,double) in rows.items():
                    if (h3,h4)!=(-1,1):
                        if max(abs(value),abs(pole),abs(double))>1.e-17:
                            raise ValueError('Sterile state in '+str(k))
                        continue
                    square = abs(value)**2
                    row = [*k,2*h1,2*h2,h3,h4]
                    h.writerow(row+[square])
                    c.writerow(row+[value.real,value.imag,pole.real,pole.imag,double.real,
                                    double.imag,square])
                    squares.append(square)
                    if abs(pole)+abs(double)>1.e-13:
                        raise ValueError('Pole in '+str((k,pole,double)))
                average = fsum(squares)/virtual.initial_states(name)
                a.writerow([*k,average])
                print(name,field,E,average,flush=True)


if __name__=='__main__':
    options = fusion.arguments(__doc__)
    virtual.run(options,['nu'],['ZZ','Zh'],TREES,'tree')
    run(options)
