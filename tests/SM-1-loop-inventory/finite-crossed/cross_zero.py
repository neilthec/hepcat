#!/usr/bin/env python3
"""Evaluate the inverse and mixed zero controls directly with MadLoop.

No survey should be trained on a null integrand. This check has no
dependency on the values of the canonical SPINAS or MadLoop controls.
"""
import argparse
import csv
from itertools import product
from math import isfinite, fsum
from pathlib import Path
import re
import sys

from inverse import NAMES, ROOT, angles, ENERGY
from match_zero import null_orders

sys.path.insert(0,str(ROOT/"tests/checks/neutral-boson-madloop"))
import scattering as mg

LIMIT = 2.e-30


def probe(i, legs, folder, tag):
    a,b,c,d = legs
    counts = dict(h=(0,),A=(-1,1),G=(-1,1))
    states = list(product(*(counts.get(x,(-1,1)) for x in legs)))
    values = mg.inputs()
    spins = {"ne":-1,"nm":-1,"nl":-1,"Ne":1,"Nm":1,"Nl":1}
    inputs = [values["MH"] if x=="h" else 0. for x in legs]
    inputs += [values[k] for k in ("MZ","MW","MH","MT","MZ","aEWM1","aS")]
    initial = len(set(s[:2] for s in states))
    # Fixed-helicity MadLoop weights already average over incident colors.
    physical = len(set(s[:2] for s in states if all(spins.get(x,h)==h for x,h in zip(legs,s))))
    for order,z,w in angles():
        log, hel = mg.scan(tag,folder,1,ENERGY,z,4,states,shell=True)
        text = log.read_text()
        for key,value in (("CTModeRun",4),("UseLoopFilter","F"),("HelicityFilterLevel",0)):
            if not re.search(r"(?m)^ +> "+key+r"\s*=\s*"+str(value)+r"\s*$",text):
                raise ValueError("Unexpected native setting "+key)
        header, = [t for t in text.splitlines() if t.startswith("INPUT")]
        if list(map(float,header.split()[1:]))!=inputs:
            raise ValueError("Invalid model or momentum inputs")
        data = [s.split()[1:] for s in text.splitlines() if s.startswith("ANSWER")]
        if [int(s[0]) for s in data]!=[-1,*range(1,len(hel)+1)]:
            raise ValueError("Missing spin state in "+str(log))
        total, fixed = None, []
        for index,*components,status in data:
            born,square,single,double,*flow = map(float,components)
            if (int(status)!=120 or born or not all(map(isfinite,map(float,components)))
                    or not 0<=square<=LIMIT or max(abs(single),abs(double))>LIMIT):
                raise ValueError("Nonzero or unstable control in "+str(log))
            if index=="-1":
                total = square
                continue
            h = hel[int(index)-1]
            if any(spins.get(x,s)!=s for x,s in zip(legs,h)):
                if square:
                    raise ValueError("Nonzero sterile state")
            fixed.append(square)
        if abs(fsum(fixed)/initial-total)>1.e-11*max(fixed):
            raise ValueError("Inconsistent MadLoop spin sum")
        active = [x for x,h in zip(fixed,hel) if all(spins.get(q,s)==s for q,s in zip(legs,h))]
        yield i," ".join(legs),order,z,w,total,max(fixed),fsum(active)/physical


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("index",type=int,choices=tuple(null_orders()))
    for key in ("madgraph","ufo"):
        p.add_argument("--"+key,type=Path,required=True)
    args = p.parse_args()
    if any(Path.cwd().iterdir()):
        p.error("Run from a fresh empty directory")
    _,legs = null_orders()[args.index]
    incoming = " ".join(NAMES[x] for x in legs[:2])
    outgoing = " ".join(NAMES[x] for x in legs[2:])
    tag = "inv"+str(args.index)
    mg.physical.pair.four.prepare(args.madgraph.resolve(),args.ufo.resolve())
    mg.setup()
    strong = "G" in legs
    kind = "QCD" if strong else "QED"
    mg.export(tag,outgoing,incoming,kind)
    masses = "MU MD MS MC MB MT".split()
    if strong:
        counts = (12,6) if any(x.lower().startswith("n") for x in legs) else (36,0)
    else:
        counts = mg.COUNTS["".join(sorted(legs))]
        masses += "ME MM MTA MW".split()
    states = {"h":1,"G":16}
    initial = states.get(legs[0],2)*states.get(legs[1],2)
    folder = mg.compile_probe(tag,outgoing,counts,(mg.HERE/"pair.f").read_text(),
                              2 if legs[2]==legs[3] else 1,incoming=incoming,
                              order=kind,initial_count=initial,required_masses=masses)
    mg.link(tag,folder)
    with open("null.tsv","w") as fp:
        writer = csv.writer(fp,delimiter="\t",lineterminator="\n")
        writer.writerow(("index","process","order","cosine","weight",
                         "unpolarized","max_spin","active_square"))
        writer.writerows(probe(args.index,legs,folder,tag))


if __name__=="__main__":
    main()
