#!/usr/bin/env python3
"""Spacelike gluon-boson processes, independent direct samples and public host surveys."""
import argparse
import csv
from pathlib import Path

from inverse import run_export
from audit import check_inputs, complete, latest
from match_inverse import check_rates, FIELDS


# Exclude the null pair A h, which has its own charge-reversal test.
PAIRS = (("A","A"), ("A","Z"), ("Z","A"), ("Z","Z"), ("h","h"),
         ("Z","h"), ("h","Z"), ("W+","W+"), ("W-","W-"))


def scattering(pair):
    incoming, outgoing = pair
    final = ["W+","W-"] if incoming in ("W+","W-") else sorted(pair)
    return ["G","G",*final], ["G",incoming,"G",outgoing]


def match(root,i):
    original,legs = scattering(PAIRS[i])
    h = latest(root,"transfer",i)
    label = f"G {legs[1]} -> G {legs[3]}"
    out = dict(index=i,process=label,host_job=h.parent.name if h else "",
               grid_job=h.parent.name if h else "")
    if not complete(h):
        out["status"] = "INCOMPLETE"
        return out
    data = check_inputs(h,legs)
    if (data["finite_order"]!=dict(source=original,method="gluon_transfer",fusion_cosine_sign=1)
            or data["channel"]!="".join(legs)):
        raise ValueError("Incorrect gluon transfer or boson order")
    return check_rates(out,h,legs,data,h/"direct.tsv",True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="operation",required=True)
    run = sub.add_parser("run")
    run.add_argument("index",type=int,choices=range(len(PAIRS)))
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
        original,legs = scattering(PAIRS[args.index])
        run_export(args,original,legs,"gluon_transfer",12601+args.index)
        return
    results = [match(args.root,i) for i in range(len(PAIRS))]
    with (args.root/"transfer.tsv").open("w") as fp:
        writer = csv.DictWriter(fp,fieldnames=FIELDS,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    if args.require_complete and any(x["status"]!="PASS" for x in results):
        raise SystemExit("Unfinished gluon-boson comparisons")


if __name__=="__main__":
    main()
