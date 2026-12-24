#!/usr/bin/env python3
"""Check each noncanonical neutral region at both survey and event level."""
import argparse
import csv
import math
from pathlib import Path

from neutral import REGIONS, weight
from audit import check_inputs, complete, latest, rows, verify_grid
from match_inverse import check_rates, FIELDS


def match(root, key,points_only=False):
    h = latest(root, "host", key)
    if points_only and not complete(h):
        h = latest(root, "angle", key)
    m = latest(root, "reference", key)
    label = " ".join(key[:2])+" -> "+" ".join(key[2:])
    result = dict(index=key, process=label, host_job=h.parent.name if h else "",
                  grid_job=m.parent.name if m else "")
    if not (complete(h) and complete(m)):
        result["status"] = "INCOMPLETE"
        return result
    project = check_inputs(h,list(key))
    if project["finite_order"]["method"] != "reconstruct" or project["channel"] != key:
        raise ValueError("Incorrect physical region")
    if points_only:
        measured = rows(h/"host.tsv")
        reference = rows(m/"reference.tsv")
        for table in (reference,measured):
            verify_grid(table)
            if any(t["process"]!=key or not math.isfinite(float(t["square"]))
                   or float(t["square"])<=0 for t in table):
                raise ValueError("Wrong physical region or invalid square")
        delta = max(abs(float(r["square"])/float(s["square"])-1)
                    for r,s in zip(measured,reference))
        return dict(result,points=len(reference),max_point_relative=delta,
                    status="POINTS_AGREE" if delta<=1.e-7 else "POINT_REVIEW")
    return check_rates(result,h,list(key),project,m/"reference.tsv",weight(key)=="loop squared")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--require-complete",action="store_true")
    p.add_argument("--points-only",action="store_true")
    args = p.parse_args()
    results = [match(args.root,k,args.points_only) for k in REGIONS]
    fields = ["index","process","status","host_job","grid_job","points",
              "max_point_relative"] if args.points_only else FIELDS
    filename = "crossed-points.tsv" if args.points_only else "crossed.tsv"
    with (args.root/filename).open("w") as fp:
        writer = csv.DictWriter(fp, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    expected = "POINTS_AGREE" if args.points_only else "PASS"
    if args.require_complete and any(r["status"]!=expected for r in results):
        raise SystemExit("Unfinished crossed neutral comparisons")


if __name__=="__main__":
    main()
