#!/usr/bin/env python3
"""Check each noncanonical neutral region at both survey and event level."""
import argparse
import csv
from pathlib import Path

from neutral import REGIONS, weight
from audit import check_inputs, complete, latest
from match_inverse import check_rates, FIELDS


def match(root, key):
    h = latest(root, "host", key)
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
    return check_rates(result,h,list(key),project,m/"reference.tsv",weight(key)=="loop squared")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--require-complete",action="store_true")
    args = p.parse_args()
    results = [match(args.root,k) for k in REGIONS]
    with (args.root/"crossed.tsv").open("w") as fp:
        writer = csv.DictWriter(fp, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    if args.require_complete and any(r["status"]!="PASS" for r in results):
        raise SystemExit("Unfinished crossed neutral comparisons")


if __name__=="__main__":
    main()
