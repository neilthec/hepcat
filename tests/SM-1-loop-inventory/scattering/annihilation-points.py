"""Recheck retained MadLoop grids and MG radiation points for fermion beams."""
import argparse
import csv
import json
from math import isclose, isfinite
from pathlib import Path
import sys

from annihilation import catalog


def require(condition, message):
    if not condition:
        raise ValueError(message)


def table(path, separator='\t'):
    with path.open() as stream:
        return list(csv.DictReader(stream,delimiter=separator))


def audit(host,source,legs):
    data = json.loads((host/"inputs.json").read_text())
    require(data["legs"]==legs and data["boson_inverse"]["source"]==source
            and data["energy_GeV"]==500 and data["abs_cos_max"]==.8
            and data["maximum_radiated_fraction"]==.04 and not data["pdf"]
            and not data["widths"] and data["sampling"]=="signed smooth",
            "Different observable")
    dest = host/"native"
    rows = table(dest/"points.tsv")
    angles = int(json.loads((dest/"sampling.json").read_text())["angles"])
    virtual = table(dest/"virtual.csv",",")
    raw = table(dest/"source-virtual.csv",",")
    require(angles>=4 and angles%2==0 and len(raw)==len(virtual)==angles,
            "Missing source or converted points")
    target = (''.join(legs[:2]),''.join(legs[2:]))
    for grid,key in ((raw,(''.join(source[:2]),source[2])), (virtual,target)):
        require(all((r["process"],r["field"])==key and float(r["energy"])==500
                    and float(r["mu"])==data["model"]["scale"] and abs(float(r["cosine"]))<.8
                    and float(r["born"])>0 for r in grid), "Grid coordinates or labels changed")
    terms = ("born","virtual","pole","soft","integrated_pole")
    tests = {(r["term"],float(r["cosine"]),float(r["fraction"]) if r["fraction"] else None):r
             for r in rows}
    expected = {(t,float(r["cosine"]),None) for t in terms for r in virtual}
    orders = ("A","G") if data["real_gluon"] else ("A",)
    reals = {("real "+g,z,w) for g in orders for z in (-.4,.3) for w in (.023,1e-4,1e-6)}
    require(len(expected)==5*angles and len(tests)==len(rows) and set(tests)==expected|reals,
            "Missing or repeated virtual or real test")
    def value(t,z,key):
        return float(tests[t,z,None][key])
    poles = []
    for point in virtual:
        z = float(point["cosine"])
        require(float(point["born"])==value("born",z,"reference"), "Wrong Born input")
        for key in ("spinas","reference"):
            poles.append(abs(value("pole",z,key)+value("integrated_pole",z,key))/value("born",z,key))
    require(all(0<=p<1e-7 for p in poles),"Unresolved pole")
    discrepancies = {True:[],False:[]}
    for (_,z,w),row in tests.items():
        reference = float(row["reference"])
        norm = reference if w is not None else value("born",z,"reference")
        err = abs(float(row["spinas"])-reference)/norm
        require(norm>0 and isfinite(err) and err<1e-7
                and isclose(err,float(row["normalized_error"]),rel_tol=1e-12),
                "Inconsistent or failed point comparison")
        discrepancies[w is None].append(err)
    return dict(angles=angles, real_count=len(reals), max_virtual_over_born=max(discrepancies[True]),
                max_real_relative=max(discrepancies[False]), max_pole_over_born=max(poles))


def report(hosts):
    for i,(_,source,target) in catalog().items():
        name = ' '.join(target[:2])+' -> '+' '.join(target[2:])
        row = dict(index=i, process=name, status="pending")
        selected = [root for root in hosts if (root/str(i)/"inputs.json").exists()]
        if selected:
            require(len(selected)==1,"Ambiguous host for "+name)
            row["run"] = selected[0].name
            try:
                row.update(**audit(selected[0]/str(i),source,target),status="compared")
            except (ValueError, OSError, KeyError, ZeroDivisionError) as exc:
                row.update(status="unverified",notes=str(exc))
        yield row


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hosts",nargs="+",type=Path)
    parser.add_argument("--require-complete",action="store_true")
    args = parser.parse_args()
    fields = ("index","process","status","run","angles","real_count","max_virtual_over_born",
              "max_real_relative","max_pole_over_born","notes")
    writer = csv.DictWriter(sys.stdout,fields,delimiter="\t",lineterminator="\n")
    writer.writeheader()
    rows = list(report(args.hosts))
    writer.writerows(rows)
    if args.require_complete and any(r["status"]!="compared" for r in rows):
        sys.exit(1)
