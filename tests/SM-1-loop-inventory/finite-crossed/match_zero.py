#!/usr/bin/env python3
"""Audit independently generated nulls alongside the canonical SPINAS and MadLoop grids."""
import argparse
import csv
from pathlib import Path
import math

from inverse import channels, ZERO
from audit import complete, latest, rows, verify_grid

FIELDS = ("index process status spinas_job ml_job inverse_job "
          "max_spinas max_canonical max_inverse max_inverse_spin").split()


def null_orders():
    """Map the 6 inverses and 8 mixed crossings to their canonical identifiers."""
    orders, crossed = {}, []
    for i, row in enumerate(channels()):
        if row not in ZERO:
            continue
        a,b,c,d = row.split()
        orders[i] = i,[c,d,a,b]
        if (a,b)==("G","G"):
            # Cross the antiparticle into a gluon beam. For self-conjugate
            # bosons each daughter can be chosen as the second beam.
            crossed += [(i,[a,c,b,c if c.startswith("n") else d]),
                        (i,[a,d,b,d if c.startswith("n") else c])]
    orders.update(enumerate(crossed,55))
    return orders


def match(root, i):
    original,legs = null_orders()[i]
    row = channels()[original]
    inverse = " ".join(legs)
    a,b,c,d = legs
    host,ml = [latest(root,k,original) for k in ("zero","ml")]
    probe = latest(root,"inversezero",i)
    out = dict(index=i,process=f"{a} {b} -> {c} {d}",status="INCOMPLETE")
    for key,folder in zip(("spinas_job","ml_job","inverse_job"),(host,ml,probe)):
        if folder:
            out[key] = folder.parent.name
    if not all(map(complete,(host,ml,probe))):
        return out
    h,m,r = rows(host/"finite.tsv"),rows(ml/"reference.tsv"),rows(probe/"null.tsv")
    if any(u["process"]!=row for u in m) or any(
            u["process"]!=inverse or int(u["index"])!=i for u in r):
        raise ValueError("Incorrect process in null grid")
    for table,column,key in ((h,"square","spinas"),(m,"square","canonical"),
                             (r,"active_square","inverse"),(r,"max_spin","inverse_spin"),
                             (r,"unpolarized","")):
        verify_grid([dict(t,square=t[column]) for t in table])
        values = [float(t[column]) for t in table]
        if not all(math.isfinite(v) and 0<=v<=2.e-30 for v in values):
            raise ValueError("Nonzero control")
        if key:
            out["max_"+key] = max(values)
    out["status"] = "ZERO_CHECK"
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--require-complete",action="store_true")
    args = p.parse_args()
    results = [match(args.root,i) for i in null_orders()]
    with (args.root/"inverse-zero.tsv").open("w") as fp:
        writer = csv.DictWriter(fp,fieldnames=FIELDS,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    if args.require_complete and any(x["status"]!="ZERO_CHECK" for x in results):
        raise SystemExit("Unfinished null comparisons")


if __name__=="__main__":
    main()
