#!/usr/bin/env python3
"""Compare fresh native surveys while preserving the first statistical comparison."""
import argparse
import csv
from pathlib import Path

from match_inverse import match, SOURCES
from neutrino import cases as nu_cases, match as nu_match
from match import REGIONS, match as region_match
from lepton import FIELDS_IN_ORDER, match as lepton_match, scattering
from audit import complete,compare,latest,check_inputs,pull,resolved_native_rate,weight

FIELDS = ("index process host_job initial_status initial_pb initial_error_pb "
          "initial_calls initial_pull follow_job status follow_pb follow_error_pb "
          "follow_calls madloop_16_pb follow_pull ch_pull me_pull").split()


def review(root,i,region=False,transfer=False,lepton=False):
    if lepton:
        _,legs = scattering(FIELDS_IN_ORDER[i])
        first_kind, follow_kind, measure = "elastic", "recheck", lepton_match
    elif transfer:
        legs = list(nu_cases())[i][1]
        first_kind, follow_kind, measure = "transfer", "nativecheck", nu_match
    elif region:
        legs = list(i)
        first_kind, follow_kind, measure = "host", "regioncheck", region_match
    else:
        legs = SOURCES[i][2:]+SOURCES[i][:2]
        first_kind, follow_kind, measure = "inverse", "follow", match
    follow = latest(root,follow_kind,i)
    if not follow:
        return None
    if weight(legs)!="loop squared":
        raise ValueError("No independent loop-induced survey for this observable")
    initial = measure(root,i)
    out = dict(index=i,process=initial["process"],host_job=initial["host_job"],
               initial_status=initial["status"],follow_job=follow.parent.name,status="INCOMPLETE")
    if initial["status"]=="INCOMPLETE" or not complete(follow):
        return out
    h = latest(root,first_kind,i)
    project = check_inputs(h,legs)
    first = check_inputs(h/"native",legs)
    new = check_inputs(follow,legs)
    if len({project["seed"],first["seed"],new["seed"]})!=3:
        raise ValueError("Survey seed reused")
    for k in ("polbeam1","polbeam2"):
        if first["run_card"].get(k)!=new["run_card"].get(k):
            raise ValueError("Different beam polarization")
    compare.compare(h,follow)
    rates = compare.rates(h,out["process"],"pb",("n_calchep","MadEvent"))
    r = compare.rates(follow,out["process"],"pb",("MG5_aMC",))["MG5_aMC"]
    if not (r[1]>0 and r[2]>initial["native_calls"]):
        raise ValueError("Need a higher-statistics survey with a positive uncertainty")
    fine = initial["madloop_16_pb"]
    out.update(initial_pb=initial["native_pb"],initial_error_pb=initial["native_error_pb"],
               initial_calls=initial["native_calls"],initial_pull=initial["native_pull"],
               follow_pb=r[0],follow_error_pb=r[1],follow_calls=r[2],madloop_16_pb=fine,
               follow_pull=pull(r,(fine,0.)),ch_pull=pull(rates["n_calchep"],r),
               me_pull=pull(rates["MadEvent"],r))
    if abs(fine-initial["madloop_8_pb"])>=r[1]:
        out["status"] = "GRID_REVIEW"
    elif (not resolved_native_rate(r,fine) or
          max(abs(out[key]) for key in ("follow_pull","ch_pull","me_pull"))>4):
        out["status"] = "RATE_REVIEW"
    else:
        out["status"] = "FOLLOWUP_AGREES"
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    kind = p.add_mutually_exclusive_group()
    kind.add_argument("--transfer",action="store_true")
    kind.add_argument("--lepton",action="store_true")
    args = p.parse_args()
    if args.lepton:
        summaries = [r for i,_ in enumerate(FIELDS_IN_ORDER) if (r:=review(args.root,i,lepton=True))]
    elif args.transfer:
        summaries = [r for i,_ in enumerate(nu_cases()) if (r:=review(args.root,i,transfer=True))]
    else:
        summaries = [r for i in SOURCES if (r:=review(args.root,i))]
        summaries += [r for i in REGIONS if (r:=review(args.root,i,region=True))]
    with (args.root/"follow.tsv").open("w") as fp:
        writer = csv.DictWriter(fp,fieldnames=FIELDS,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(summaries)


if __name__=="__main__":
    main()
