#!/usr/bin/env python3
"""Generate and integrate independent finite MadLoop matrix elements.

Run one index per fresh process, in an empty directory. The existing
validation drivers specialize MadLoop to the model-1 parameters and
on-shell counterterms. No HEPCAT weights or projects are used here.
"""
import argparse
import csv
from functools import partial
from importlib import import_module
from math import isfinite, sqrt, pi
from pathlib import Path
import sys

from sector import channels, CHECKS, ENERGY, ZERO, NEUTRINOS, angles, weight


def driver(group, module):
    sys.path.insert(0, str(CHECKS/(group+"-madloop")))
    return import_module(module)


def induced(args, legs, grid):
    a,b,c,d = legs
    fusion = driver("gluon-lepton", "fusion")
    fusion.physical.pair.four.prepare(args.mg, args.ufo)
    fusion.setup()
    with open("flows.csv", "w") as fp:
        writer = csv.writer(fp)
        if a == "G":
            if c=="G":
                m = driver("gluon-current", "currents_gg")
                name = "g"+d
            elif c in ("e", "m", "l", *NEUTRINOS):
                m = driver("gluon-lepton", "leptons")
                name = c
            else:
                m = driver("gluon-boson", "bosons")
                name = c+d
            fusion.export(name, m.SLOTS[name])
            folder = m.build(name)
            if m.__name__=="bosons":
                from matched import link
                link(name,folder)
            for e,z in grid:
                if c=="G":
                    _,row = m.check(name,folder,e,z,writer)
                elif m.__name__=="bosons":
                    row = m.check(name,folder,1,e,z,4,writer,True)[-1]
                else:
                    row = m.check(name,folder,1,e,z,4,writer)[-1]
                yield (e,z), row[-1]
        else:
            if c in NEUTRINOS:
                m = driver("neutrino-boson","neutrinos")
                name = a+b
                m.export(name,c)
                counts = m.INDUCED[name]
                folder = m.build(name,c,counts)
                probe = partial(m.probe,name,c,folder)
            else:
                m = driver("neutral-boson","scattering")
                name = "".join(legs)
                fusion.export(name," ".join(name[2:]).lower()," ".join(name[:2]).lower(),"QED")
                counts = m.COUNTS[name]
                folder = m.build(name)
                probe = partial(m.probe,name,folder)
            for e,z in grid:
                _,rows,total = probe(e,z,writer,typed=len(counts)==3 and bool(counts[2]))
                if any(abs(p)+abs(q)>1.e-13 for _,p,q in rows.values()):
                    raise ValueError("Pole in loop-induced amplitude")
                # MadLoop already divides by the final-state factorial.
                yield (e,z), total[0]*(2 if c==d else 1)


def finite(args, legs, grid):
    a,b,c,d = legs
    name = "".join(legs)
    if name=="hhhh":
        m = driver("closed-hhhh","scalar")
        m.generate(args.mg,args.ufo)
        folder = m.compile_probe()
        # The scalar probe evaluates each angle and its mirror.
        m.GRID = [(e,z) for e,z in grid if z>0]
        m.pairs.generate_log = partial(m.pairs.generate_log, grid=m.GRID+[(e,-z) for e,z in m.GRID])
        for point,(born,v,p) in m.scan(folder,1,4).items():
            tree,dp,dv = m.variation(*point,1)
            if max(abs(tree-born),abs(p+dp))>1.e-11:
                raise ValueError("Failed scalar Born or pole test")
            yield point, born*(born+2*(v.real+dv))
    elif a in NEUTRINOS:
        if a==c:
            m = driver("exchange-pair","exchange")
            key = "neutrino"
            m.SLOTS = {key:m.SLOTS[key]}
            m.generate(args.mg,args.ufo)
        else:
            m = driver("neutral-pair","portal")
            key = "nu"
            m.SLOTS = {key:m.SLOTS[key]}
            m.physical.pair.four.prepare(args.mg,args.ufo)
            m.populate()
        m.GRID = grid
        m.generate_log = partial(m.generate_log, grid=grid)
        folder = m.compile_probe(key)
        for point,rows in m.combine(key,folder,a,c,1,"shell").items():
            yield point, rows[()][0]+rows[()][3]
    elif c in NEUTRINOS and weight(legs)!="loop squared":
        m = driver("neutrino-boson","neutrinos")
        v = m.virtual
        v.POINTS = grid
        v.decays.prepare(args.mg,args.ufo)
        v.export(a+b,"nu")
        folder = v.compile_probe(a+b,"nu",m.TREES[a+b+"nu"])
        for (_,e,z),(_,row,check) in v.combine(a+b,"nu",c,folder).items():
            if max(check)>1.e-9:
                raise ValueError("Neutrino Born or pole check failed")
            yield (e,z), row[0]+row[3]
    elif name in ("ZZZZ","ZZhh"):
        m = driver("neutral-elastic","elastic")
        m.POINTS = grid
        m.virtual.decays.prepare(args.mg,args.ufo)
        m.export(name)
        folder = m.compile_probe(name,m.COUNTS[name])
        for point,(_,row,check) in m.combine(name,folder).items():
            if max(check)>1.e-8:
                raise ValueError("Elastic Born or pole check failed")
            yield point, row[0]+row[3]
    else:
        yield from induced(args,legs,grid)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("index",type=int,choices=range(55))
    p.add_argument("--mg",type=Path,required=True)
    p.add_argument("--ufo",type=Path,required=True)
    args = p.parse_args()
    args.mg,args.ufo = args.mg.resolve(),args.ufo.resolve()
    row = channels()[args.index]
    legs = row.split()
    grid = [(ENERGY,z) for _,z,_ in angles()]
    values = dict(finite(args,legs,grid))
    if set(values)!=set(grid) or not all(map(isfinite,values.values())):
        raise ValueError("Invalid or incomplete MadLoop grid")
    if row in ZERO and max(map(abs,values.values()))>2.e-30:
        raise ValueError("Failed zero check")
    params = driver("neutral-decay-zero","zeros").inputs()
    masses = dict(G=0.,A=0.,Z=params["MZ"],h=params["MH"],e=params["Me"],m=params["MM"],
                  l=params["MTA"],ne=0.,nm=0.,nl=0.)
    masses.update({"W+":params["MW"],"W-":params["MW"]})
    def momentum(a,b):
        m,n = [masses[x] if x in masses else masses[x.lower()] for x in (a,b)]
        return sqrt((ENERGY**2-(m+n)**2)*(ENERGY**2-(m-n)**2))/(2*ENERGY)
    factor = 389379338.*momentum(*legs[2:])/(32*pi*ENERGY**2*momentum(*legs[:2]))
    symmetry = 2 if legs[2]==legs[3] else 1
    with open("reference.tsv","w") as fp:
        writer = csv.writer(fp,delimiter="\t",lineterminator="\n")
        writer.writerow(("process","order","cosine","weight","square","pb"))
        for order,z,w in angles():
            square = values[ENERGY,z]/symmetry
            writer.writerow((row,order,z,w,square,w*factor*square))


if __name__=="__main__":
    main()
