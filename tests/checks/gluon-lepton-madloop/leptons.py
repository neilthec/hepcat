#!/usr/bin/env python3
"""Loop-induced gg -> lepton pairs with all six quark masses."""
from itertools import product
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from fusion import arguments, compile_probe, event, inputs, run

HERE = Path(__file__).resolve().parent
SLOTS = dict(e='e- e+',m='mu- mu+',l='ta- ta+',ne='ve ve~',nm='vm vm~',nl='vt vt~')
POINTS = ((110,.3),(250,-.4),(500,.27))


def is_neutrino(name):
    return name.startswith('n')


def build(name):
    counts = (12,6) if is_neutrino(name) else (36,12)
    return compile_probe(name,SLOTS[name],counts,(HERE/'pair.f').read_text())


def check(name,folder,scale,energy,angle,mode,raw_csv):
    spins = list(product((-1,1),repeat=4))
    mass = 0. if is_neutrino(name) else inputs()[dict(e='Me',m='MM',l='MTA')[name]]
    rows,total = event(name,folder,scale,energy,angle,mode,raw_csv,spins,[mass])
    physical = []
    for row in rows:
        i,j,h,k,sq = row[-5:]
        # The color-summed square is twice the squared flow coefficient.
        if (is_neutrino(name) or i!=j or h!=k) and sq>2.e-30:
            raise ValueError('Unexpected spin component in '+name)
        if is_neutrino(name) and (h,k)!=(-1,1):
            if sq:
                raise ValueError('Nonzero sterile state in '+name)
        else:
            physical.append(row)
    return [*physical,total]


if __name__=='__main__':
    run(arguments(__doc__),SLOTS,POINTS,'field',build,check,is_neutrino)
