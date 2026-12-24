#!/usr/bin/env python3
"""Elastic gluon-lepton processes, independent direct samples and public host surveys."""
import argparse
import csv
from pathlib import Path

from inverse import run_export
from audit import check_inputs,complete,latest
from match_inverse import check_rates,FIELDS


FIELDS_IN_ORDER = tuple("eEmMlL")


def scattering(field):
    original = ["G","G",field.lower(),field.upper()]
    return original, ["G",field,"G",field]


def match(root,i):
    field = FIELDS_IN_ORDER[i]
    original,legs = scattering(field)
    h = latest(root,"elastic",i)
    label = f"G {field} -> G {field}"
    out = dict(index=i,process=label,host_job=h.parent.name if h else "",
               grid_job=h.parent.name if h else "")
    if not complete(h):
        out["status"] = "INCOMPLETE"
        return out
    data = check_inputs(h,legs)
    if (data["finite_order"]!=dict(source=original,method="spacelike",gluon_cosine_sign=1)
            or data["channel"]!=field.lower()):
        raise ValueError("Incorrect gluon transfer or lepton")
    return check_rates(out,h,legs,data,h/"direct.tsv",True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="operation",required=True)
    run = sub.add_parser("run")
    run.add_argument("index",type=int,choices=range(len(FIELDS_IN_ORDER)))
    run.add_argument("--precision",choices=("auto","quadruple"),default="quadruple")
    for key in ("build","spinas","madgraph","calchep","ufo"):
        run.add_argument("--"+key,type=Path,required=True)
    audit = sub.add_parser("audit")
    audit.add_argument("root",type=Path)
    audit.add_argument("--require-complete",action="store_true")
    args = p.parse_args()
    if args.operation=="run":
        if any(Path.cwd().iterdir()):
            p.error("Run in a fresh empty directory")
        original,legs = scattering(FIELDS_IN_ORDER[args.index])
        run_export(args,original,legs,"spacelike",12487+args.index)
        stem = Path("project/formulas")/(original[2]+".elastic_squared")
        for ext in (".tex",".wl"):
            text = Path(str(stem)+ext).read_text()
            if not text.strip() or (ext==".wl" and ("LoopT" not in text or "LoopSimplex" not in text)):
                raise ValueError("Missing symbolic spacelike projection")
        return
    results = [match(args.root,i) for i in range(len(FIELDS_IN_ORDER))]
    with (args.root/"elastic.tsv").open("w") as fp:
        writer = csv.DictWriter(fp,fieldnames=FIELDS,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    if args.require_complete and any(x["status"]!="PASS" for x in results):
        raise SystemExit("Unfinished gluon-lepton comparisons")


if __name__=="__main__":
    main()
