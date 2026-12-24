#!/usr/bin/env python3
"""Spacelike gluon-boson processes, independent direct samples and public host surveys."""
import argparse
import csv
import json
import math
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


def replay_grid(folder,data):
    """Audit a new physical grid at fixed reduction precision."""
    from audit import rows
    from inverse import angles
    from probe_inverse import null_event, verify_points, verify_reduction
    replay = check_inputs(folder,data["legs"])
    ref = json.loads((folder/"native/inputs.json").read_text())
    for key in ("legs","masses","model","finite_order","widths"):
        if replay[key]!=data[key] or ref[key]!=data[key]:
            raise ValueError("Inconsistent gluon transfer replay "+key)
    if ref["run_card"]["CTModeRun"]!=4:
        raise ValueError("Replay needs fixed quadruple reduction")
    verify_reduction((folder/"probe.log").read_text(),data["model"],4)
    for row,(n,z,_) in zip(rows(folder/"kinematics.tsv"),angles(),strict=True):
        if int(row["order"])!=n or not math.isclose(float(row["cosine"]),z,abs_tol=1e-14,rel_tol=0):
            raise ValueError("Replayed angle changed")
        stored = [float(row[f"p{i}_{k}"]) for i in range(1,5) for k in "Exyz"]
        expected = null_event(data["masses"],float(row["cosine"]))
        if stored!=list(expected):
            raise ValueError("Replayed momenta changed")
    table = rows(folder/"points.tsv")
    verify_points(table)
    return table


def match(root,i,replay=None):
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
    raw = check_rates(out,h,legs,data,h/"direct.tsv",True)
    if replay is None:
        return raw
    out = dict(raw,raw_status=raw["status"],raw_max_point_relative=raw["max_point_relative"])
    replacement = latest(replay,"point",i)
    if replacement is None:
        return out
    if not complete(replacement):
        out["status"]="REPLAY_INCOMPLETE"
        return out
    from audit import rows
    sample = replay_grid(replacement,data)
    previous = rows(h/"host.tsv")
    out["max_host_change"] = max(abs(float(a["square"])/float(b["spinas"])-1)
                                 for a,b in zip(previous,sample,strict=True))
    if out["max_host_change"]>1.e-7:
        raise ValueError("Gluon transfer callback changed under azimuth rotation")
    out["grid_job"] = replacement.parent.name
    return check_rates(out,h,legs,data,replacement/"points.tsv",True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="operation",required=True)
    run = sub.add_parser("run")
    run.add_argument("index",type=int,choices=range(len(PAIRS)))
    run.add_argument("--precision",choices=("auto","quadruple"),default="quadruple")
    for key in ("build","spinas","madgraph","calchep","ufo"):
        run.add_argument("--"+key,type=Path,required=True)
    probe = sub.add_parser("probe",help="Check the physical order without rerunning the survey")
    probe.add_argument("index",type=int,choices=range(len(PAIRS)))
    probe.add_argument("--precision",choices=("auto","quadruple"),default="quadruple")
    probe.add_argument("--null-replay",action="store_true")
    for key in ("build","spinas","madgraph","ufo"):
        probe.add_argument("--"+key,type=Path,required=True)
    audit = sub.add_parser("audit")
    audit.add_argument("root",type=Path)
    audit.add_argument("--require-complete",action="store_true")
    audit.add_argument("--replay-root",type=Path,help="Include checked point-JOB/INDEX grids")
    audit.add_argument("--output",type=Path)
    args = p.parse_args()
    if args.operation in ("run","probe"):
        if any(Path.cwd().iterdir()):
            p.error("Run in a fresh empty directory")
        original,legs = scattering(PAIRS[args.index])
        if args.operation=="probe":
            from probe_inverse import probe_legs
            probe_legs(args,original,legs,"gluon_transfer")
        else:
            run_export(args,original,legs,"gluon_transfer",12601+args.index)
        return
    results = [match(args.root,i,args.replay_root) for i in range(len(PAIRS))]
    fields = FIELDS
    target = args.root/"transfer.tsv"
    if args.replay_root:
        fields = [*FIELDS,"raw_status","raw_max_point_relative","max_host_change"]
        target = args.root/"transfer-replay.tsv"
    with (args.output or target).open("w") as fp:
        writer = csv.DictWriter(fp,fieldnames=fields,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    if args.require_complete and any(x["status"]!="PASS" for x in results):
        raise SystemExit("Unfinished gluon-boson comparisons")


if __name__=="__main__":
    main()
