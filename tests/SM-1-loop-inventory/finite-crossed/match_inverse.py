#!/usr/bin/env python3
"""Check each inverse crossing against a fresh direct MadLoop angular grid."""
import argparse
import csv
import math
from pathlib import Path

from inverse import ENERGY, SOURCES, weight
from native_mg import beam_polarizations
from audit import check_constant_rate, calchep_common_pb, check_inputs, compare, complete, latest, pull, resolved_native_rate, rows, verify_grid

FIELDS = ("index process status host_job grid_job max_point_relative "
          "madloop_8_pb madloop_16_pb ch_pb ch_error_pb ch_calls me_pb me_error_pb me_calls "
          "native_pb native_error_pb native_calls ch_pull ch_common_pull me_pull native_pull "
          "ch_native_pull me_native_pull max_single max_double stability_codes "
          "native_unpolarized_16_pb active_configs constant_pb constant_points constant_max_relative").split()


def match(root, i):
    a,b,c,d = original = SOURCES[i]
    legs = [c,d,a,b]
    name = f"{c} {d} -> {a} {b}"
    native = weight(original)=="loop squared"
    h = latest(root,"inverse",i)
    m = h if native else latest(root,"virtual",i)
    out = dict(index=i, process=name, host_job=h.parent.name if h else "",
               grid_job=m.parent.name if m else "")
    if not (complete(h) and complete(m)):
        out["status"] = "INCOMPLETE"
        return out
    data = check_inputs(h,legs)
    if data["finite_order"]["method"]!="CPT" or data["finite_order"]["source"]!=original:
        raise ValueError("Incorrect beam transformation")
    return check_rates(out,h,legs,data,m/"direct.tsv",native)


def check_rates(out,h,legs,data,grid,native):
    name = out["process"]
    rates = compare.rates(h,name,"pb",("n_calchep","MadEvent"))
    if native:
        inputs = check_inputs(h/"native",legs)
        if data["seed"]==inputs["seed"]:
            raise ValueError("Correlated surveys")
        compare.compare(h,h/"native")
        rates.update(compare.rates(h/"native",name,"pb",("MG5_aMC",)))
    measured = rows(h/"host.tsv")
    reference = rows(grid)
    verify_grid(measured)
    verify_grid(reference)
    if not all(float(r["square"])>0 for r in reference):
        raise ValueError("Nonpositive independent reference")
    out["max_point_relative"] = max(abs(float(u["square"])/float(v["square"])-1)
                                    for u,v in zip(measured,reference))
    flags = []
    if grid.name=="reference.tsv":
        if not all(r["process"]=="".join(legs) for r in reference+measured):
            raise ValueError("Wrong physical crossing in recomputed grid")
    elif native:
        codes = {int(r["status"]) for r in reference}
        out["stability_codes"] = ",".join(str(s) for s in sorted(codes))
        if any(code//100%10==4 for code in codes):
            flags.append("UNSTABLE")
        for term in ("single","double"):
            vals = [abs(float(r[term])) for r in reference]
            if not all(map(math.isfinite,vals)):
                raise ValueError("Nonfinite pole")
            out["max_"+term] = max(vals)
            if max(vals)>1.e-7*max(float(r["square"]) for r in reference):
                flags.append(term.upper()+"_POLE_REVIEW")
    def momentum(x,y):
        return math.sqrt((ENERGY**2-(x+y)**2)*(ENERGY**2-(x-y)**2))/(2*ENERGY)
    masses = data["masses"]
    jac = 389379338.*momentum(*masses[2:])/(32*math.pi*ENERGY**2*momentum(*masses[:2]))
    for n in ("8","16"):
        out["madloop_"+n+"_pb"] = jac*math.fsum(float(r["square"])*float(r["weight"])
                                                for r in reference if r["order"]==n)
    if native and beam_polarizations(legs):
        selection = beam_polarizations(legs)
        if any(inputs["run_card"].get(k)!=v for k,v in selection.items()):
            raise ValueError("Missing or wrong native polarization")
        count = math.prod({"A":2,"Z":3,"h":1}.get(x,2) for x in legs[2:]+[t for t in legs[:2] if t in ("A","Z","h")])
        for r in reference:
            if int(r["physical_configs"])!=count or not math.isclose(
                    float(r["square"]),2**len(selection)*float(r["unpolarized"]),rel_tol=1e-7):
                raise ValueError("Unverified active neutrino beam states")
        out["active_configs"] = count
        out["native_unpolarized_16_pb"] = jac*math.fsum(
            float(r["unpolarized"])*float(r["weight"]) for r in reference if r["order"]=="16")
    fine = out["madloop_16_pb"]
    if out["max_point_relative"]>1.e-7:
        flags.append("POINT_REVIEW")
    if any(0 < r[1] < abs(fine-out["madloop_8_pb"]) for r in rates.values()):
        flags.append("GRID_REVIEW")
    for source,r in rates.items():
        prefix = {"n_calchep":"ch","MadEvent":"me","MG5_aMC":"native"}[source]
        out[prefix+"_pb"], out[prefix+"_error_pb"], out[prefix+"_calls"] = r
        if r[1]>0:
            out[prefix+"_pull"] = pull(r,(fine,0.))
        elif source=="MG5_aMC":
            raise ValueError("Expected positive native MC uncertainty")
        else:
            common = calchep_common_pb(r) if source=="n_calchep" else r
            check_constant_rate(out,common,measured,reference,masses)
        if native and source!="MG5_aMC":
            out[prefix+"_native_pull"] = pull(r,rates["MG5_aMC"])
    if rates["n_calchep"][1]:
        out["ch_common_pull"] = pull(calchep_common_pb(rates["n_calchep"]),(fine,0.))
    if ((native and not resolved_native_rate(rates["MG5_aMC"],fine)) or
            any(abs(out[k])>4 for k in out if k.endswith("_pull") and k!="ch_pull")):
        flags.append("RATE_REVIEW")
    out["status"] = ",".join(flags) if flags else "PASS"
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--require-complete",action="store_true")
    args = p.parse_args()
    results = [match(args.root,i) for i in SOURCES]
    with (args.root/"inverse.tsv").open("w") as fp:
        writer = csv.DictWriter(fp, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    if args.require_complete and any(r["status"]!="PASS" for r in results):
        raise SystemExit("Unfinished inverse comparisons")


if __name__=="__main__":
    main()
