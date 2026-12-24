#!/usr/bin/env python3
"""Direct physical inverse MadLoop virtual weights with separately matched OS shifts."""
import argparse
import csv
from functools import partial
from itertools import product
from math import fsum, isfinite
from pathlib import Path
import sys

from inverse import ROOT, SOURCES, weight, ENERGY, angles

TARGETS = {i:legs for i,legs in SOURCES.items() if weight(legs)!="loop squared"}


def direct(args,grid):
    a,b,c,d = TARGETS[args.index]
    tests = ROOT/"tests/checks"
    if a.startswith("n"):
        # The reference driver permutes entire charged-lepton generations
        # and Yukawas in the UFO so that c,d occupy the initial slots.
        sys.path.insert(0,str(tests/"neutral-pair-madloop"))
        import portal as p
        p.SLOTS = {"nu":p.SLOTS["nu"]}
        p.physical.pair.four.prepare(args.madgraph.resolve(),args.ufo.resolve())
        p.populate()
        p.GRID = grid
        p.generate_log = partial(p.generate_log,grid=grid)
        folder = p.compile_probe("nu")
        for coord,spins in p.combine("nu",folder,c,a,1,"shell").items():
            yield coord, spins[()][0]+spins[()][3]
        return

    sys.path.insert(0,str(tests/"neutral-elastic-madloop"))
    import elastic as e
    import neutrinos as n
    v = e.virtual
    v.decays.prepare(args.madgraph.resolve(),args.ufo.resolve())
    final = a+b
    divisor = 2 if a==b else 1
    if c=="h":
        name = "hh"+final
        e.POINTS = grid
        e.export(name)
        folder = e.compile_probe(name,e.COUNTS[final+"hh"])
        raw = e.read(name,folder)
    else:
        name = "nu"+final
        initial = v.LABELS["nu"]
        last = " ".join(final).lower()
        v.physical.pair.generate(name,["import model FullDecays-full",
            f"generate {initial} > {last} QED=2 QCD=0 [virt=QED]"])
        count = 4*v.initial_states(final)
        folder = v.compile_orders(name,n.TREES[final+"nu"],initial,last,4*divisor,count)
        cfg = v.matching_card("nu",c)
        expected = [0.,0.,*v.mass(final),cfg["MZ"],cfg["MW"],cfg["MH"],cfg["MU_R"]]
        wanted = set(product((-1,1),(-1,1),*(v.SPINS[x] for x in final)))
        raw = v.read_orders(name,folder,Path(name+".raw"),cfg,grid,expected,wanted,1)

    for coord,spins in raw.items():
        energy,z = coord
        born,loop,poles = [],[],[]
        for (i,j,k,l),(B,value,pole,double) in spins.items():
            if c!="h" and (i,j)!=(-1,1):
                if abs(B)+abs(value)+abs(pole)>1.e-20:
                    raise ValueError("Nonzero sterile neutrino helicity")
                continue
            # At fixed helicity MadLoop divides by the final-state
            # factorial. Restore the full spin sum before matching CTs.
            born.append(B*divisor)
            loop.append(value.real*divisor)
            poles.append(pole.real*divisor)
        # Only the local on-shell shifts use the CPT-related Born basis.
        # The entire virtual loop above is generated in the inverse order.
        ct,check = [],[]
        for u,w in product(*(v.SPINS[x] for x in final)):
            if c=="h":
                tree,shift = e.correction(final+"hh",energy,z,(u,w,0,0))
            else:
                tree,shift = v.amplitude(final,c,energy,-z,(u,w,-1,1),"ew","physical")
            check.append(float(tree*tree))
            ct.append(shift*(2*tree))
        B = fsum(born)
        P = fsum(poles)+fsum(complex(x.uv+x.ir).real for x in ct)
        V = fsum(loop)+fsum(complex(x.finite).real for x in ct)
        if not B>0 or max(abs(B-fsum(check)),abs(P))>1.e-8*B:
            raise ValueError(f"Born or pole mismatch at {coord}: {B}, {fsum(check)}, {P}")
        yield coord,(B+V)/divisor


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("index",type=int,choices=sorted(TARGETS))
    p.add_argument("--madgraph",type=Path,required=True)
    p.add_argument("--ufo",type=Path,required=True)
    args=p.parse_args()
    if any(Path.cwd().iterdir()):
        p.error("Use an empty, disposable working directory")
    grid = [(ENERGY,z) for _,z,_ in angles()]
    values = dict(direct(args,grid))
    if set(values)!=set(grid) or not all(map(isfinite,values.values())):
        raise ValueError("Invalid or missing MadLoop point")
    with open("direct.tsv","w") as fp:
        out=csv.writer(fp,delimiter="\t",lineterminator="\n")
        out.writerow(("order","cosine","weight","square"))
        for n,z,w in angles():
            out.writerow((n,z,w,values[ENERGY,z]))


if __name__=="__main__":
    main()
