#!/usr/bin/env python3
"""Join canonical finite 2-to-2 surveys without turning missing checks into passes."""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import sys

from sector import channels, ENERGY, HERE, LIMIT, ZERO, angles, NEUTRINOS, weight
sys.path.insert(0, str(HERE.parents[2]/"csource/sm_loop_hosts"))
import compare

FIELDS = ("index process host_job madloop_job madevent_job status probe_job "
          "n_calchep_pb ch_error_pb ch_calls madevent_pb me_error_pb me_calls "
          "madloop_8_pb madloop_16_pb max_square_diff max_relative_diff "
          "ch_vs_ml me_vs_ml native_pb native_error_pb native_calls "
          "ch_vs_native me_vs_native native_vs_ml "
          "confirm_job confirm_pb confirm_error_pb confirm_calls "
          "ch_vs_confirm me_vs_confirm confirm_vs_ml "
          "ch_common_pb ch_common_error_pb ch_common_vs_ml constant_pb constant_points constant_max_relative").split()
POINTS = ("index process order cosine weight spinas madloop").split()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(path):
    with path.open() as fp:
        return list(csv.DictReader(fp, delimiter="\t"))


def latest(path, kind, i):
    cases = [p/str(i) for p in path.glob(kind+"-*")
             if p.name[len(kind)+1:].isdecimal() and (p/str(i)).is_dir()]
    if cases:
        return max(cases,key=lambda t:int(t.parent.name.split("-")[-1]))
    return None


def complete(case):
    return case and (case/"passed").is_file()


def verify_grid(table):
    grid = list(angles())
    require(len(table)==len(grid),"Missing quadrature rows")
    for r,(n,z,w) in zip(table,grid):
        require(int(r["order"])==n and abs(float(r["cosine"])-z)<1e-14 and
                abs(float(r["weight"])-w)<1e-14 and math.isfinite(float(r["square"])),
                "Incorrect angular grid or nonfinite square")


def check_inputs(folder, legs):
    data = json.loads((folder/"inputs.json").read_text())
    require(data["weight"]==weight(legs) and data["incoming_count"]==2 and
            data["status"]=="available","Wrong order or multiplicity")
    require(data["legs"]==legs and data["widths"]==0 and data["pdf"] is False and
            data["energy_GeV"]==ENERGY and data["abs_cos_max"]==LIMIT and
            not data.get("radiation"),"Wrong observable or parameters")
    # The native survey records the actual MG5 seed offset and the random
    # state after integration. A changed manifest seed alone cannot establish
    # independent sampling, even when it passes the pairwise seed check.
    if (folder/"madloop_status.tsv").is_file() or "run_card" in data:
        card = data.get("run_card", {})
        seed = card.get("iseed")
        require(type(seed) is int and 1 <= seed <= 30080 and seed == data.get("seed"),
                "Native run card and manifest seed disagree")
        require(type(card.get("survey_randinit")) is int,"Missing native random state")
    return data


def check_jacobian(rows, masses):
    a,b,c,d = masses
    def kallen(x,y):
        return (ENERGY**2-x*x-y*y)**2-4*(x*y)**2
    factor = 389379338.*math.sqrt(kallen(c,d)/kallen(a,b))/(32*math.pi*ENERGY**2)
    for r in rows:
        require(math.isclose(float(r["pb"]),factor*float(r["weight"])*float(r["square"]),
                             rel_tol=2.e-14), "MadLoop flux or quadrature weight mismatch")


def calchep_common_pb(rate):
    # CalcHEP 3.9.2 c_source/num/q_kin.c uses 389379660 pb per GeV^-2.
    # Keep the unmodified reported result. Convert both rate and error to
    # the quadrature convention only for the precision comparison.
    scale = 389379338./389379660.
    return rate[0]*scale, rate[1]*scale


def pull(a,b):
    x,dx = a[:2]
    y,dy = b[:2]
    return (x-y)/math.hypot(dx,dy)


def check_constant_rate(out, rate, measured, reference, masses):
    """Check a zero-variance two-body host survey without inventing a pull.

    The angular grids contain the spin-averaged square with the identical
    particle factor already applied. The host rate must use the grid's units.
    """
    verify_grid(measured)
    verify_grid(reference)
    square = float(measured[0]["square"])
    require(rate[1] == 0 and square > 0 and
            all(float(row["square"]) == square for row in measured),
            "Zero error requires a nonzero constant host grid")
    a,b,c,d = masses
    def momentum(x,y):
        return math.sqrt((ENERGY**2-(x+y)**2)*(ENERGY**2-(x-y)**2))
    exact = 2*LIMIT*389379338.*square*momentum(c,d)/(32*math.pi*ENERGY**2*momentum(a,b))
    require(math.isfinite(exact) and exact > 0, "Invalid constant angular integral")
    residuals = [abs(float(row["square"])/square-1) for row in reference]
    residuals.extend(abs(value/exact-1) for value in
                     (rate[0],out["madloop_8_pb"],out["madloop_16_pb"]))
    require(all(math.isfinite(x) and x <= 1.e-12 for x in residuals),
            "Zero error requires agreement with the constant integral and both MadLoop grids")
    out.update(constant_pb=exact, constant_points=len(measured),
               constant_max_relative=max(max(residuals),out.get("constant_max_relative",0.)))


def resolved_native_rate(rate, fine):
    """A large Monte Carlo error can hide even an order-of-magnitude discrepancy."""
    return math.isfinite(fine) and 0 < rate[1] < abs(fine)


def check(path, i, label):
    a,b,c,d = legs = label.split()
    reaction = f"{a} {b} -> {c} {d}"
    zero = label in ZERO
    host, ml, native = [latest(path,k,i) for k in ("zero" if zero else "host","ml","me")]
    status = []
    result = {"index":i,"process":reaction}
    for k,folder in zip(("host_job","madloop_job","madevent_job"),(host,ml,native)):
        if folder:
            result[k] = folder.parent.name
    point_rows = []
    if complete(host):
        h = rows(host/"finite.tsv")
        verify_grid(h)
        if zero:
            require(max(abs(float(r["square"])) for r in h)<=2.e-30,"Nonzero SPINAS control")
        else:
            data = check_inputs(host,legs)
            tested = compare.rates(host,reaction,"pb",("n_calchep","MadEvent"),signed=True)
            ch,me = tested["n_calchep"],tested["MadEvent"]
            for key,r in zip(("n_calchep","madevent"),(ch,me)):
                k = "ch" if key=="n_calchep" else "me"
                result[key+"_pb"],result[k+"_error_pb"],result[k+"_calls"] = r
                require(r[1]>0 or complete(ml),"Zero host error needs an independent grid")
    else:
        status.append("HOST_MISSING")
    probe = latest(path,"probe",i) if not zero else None
    if complete(probe):
        result["probe_job"] = probe.parent.name
        test = rows(probe/"finite.tsv")
        verify_grid(test)
        inputs = check_inputs(probe,legs)
        if complete(host):
            require(data["masses"]==inputs["masses"] and data["model"]==inputs["model"],
                    "Different probe and host inputs")
            require(all(math.isclose(float(t["square"]),float(r["square"]),rel_tol=1e-7)
                        for t,r in zip(test,h)), "Grid changed in the full survey")
        else:
            data,h = inputs,test
    if complete(ml):
        m = rows(ml/"reference.tsv")
        verify_grid(m)
        require(all(r["process"]==label and math.isfinite(float(r["pb"])) for r in m),
                "MadLoop grid or process mismatch")
        if zero:
            require(max(abs(float(r["square"])) for r in m)<=2.e-30,"Nonzero MadLoop control")
        else:
            coarse, fine = [math.fsum(float(r["pb"]) for r in m if int(r["order"])==n)
                            for n in (8,16)]
            result.update(madloop_8_pb=coarse,madloop_16_pb=fine)
    else:
        status.append("MADLOOP_MISSING")
    if (complete(host) or complete(probe)) and complete(ml):
        if not zero:
            check_jacobian(m, data["masses"])
        diffs = []
        for x,y in zip(h,m):
            v,u = float(x["square"]),float(y["square"])
            point_rows.append([i,reaction,y["order"],y["cosine"],y["weight"],v,u])
            diffs.append((abs(v-u), abs(v-u)/max(abs(u),abs(v)) if v!=0 or u!=0 else 0.))
        result["max_square_diff"] = max(x for x,_ in diffs)
        if not zero:
            result["max_relative_diff"] = max(x for _,x in diffs)
            if result["max_relative_diff"]>1.e-7:
                status.append("POINT_REVIEW")
        if not zero and complete(host):
            common = calchep_common_pb(ch)
            result.update(ch_common_pb=common[0], ch_common_error_pb=common[1])
            if ch[1]:
                result["ch_vs_ml"] = pull(ch,(fine,0.))
            for key,rate in (("ch_common_vs_ml",common),("me_vs_ml",me)):
                if rate[1]:
                    result[key] = pull(rate,(fine,0.))
                else:
                    check_constant_rate(result,rate,h,m,data["masses"])
            if any(0 < err < abs(fine-coarse) for err in (ch[1],me[1])):
                status.append("QUADRATURE_REVIEW")
            if any(abs(result[k])>4 for k in ("ch_common_vs_ml","me_vs_ml") if k in result):
                status.append("HOST_REVIEW")
    if not zero and weight(legs)=="loop squared":
        follow = latest(path,"confirm",i)
        seen = {data["seed"]} if complete(host) else set()
        for key,folder in (("native",native), ("confirm",follow)):
            if key=="confirm":
                # Optional higher-statistics follow-ups never replace the first survey.
                if not folder:
                    continue
                result["confirm_job"] = folder.parent.name
            if not complete(folder):
                status.append(key.upper()+"_MISSING")
                continue
            mg = check_inputs(folder,legs)
            require(mg["seed"] not in seen, "Correlated sampling seeds")
            seen.add(mg["seed"])
            if complete(host):
                compare.compare(host,folder)
            r = compare.rates(folder,reaction,"pb",("MG5_aMC",))["MG5_aMC"]
            require(r[1]>0,"Zero native sampling error")
            result[key+"_pb"],result[key+"_error_pb"],result[key+"_calls"] = r
            if complete(host):
                result["ch_vs_"+key],result["me_vs_"+key] = pull(ch,r),pull(me,r)
            if complete(ml):
                result[key+"_vs_ml"] = pull(r,(fine,0.))
            comparisons = ("ch_vs_"+key, "me_vs_"+key, key+"_vs_ml")
            if ((complete(ml) and not resolved_native_rate(r,fine)) or
                    max(abs(result.get(k,0.)) for k in comparisons)>4):
                status.append(key.upper()+"_REVIEW")
    result["status"] = ",".join(status) if status else ("ZERO_CHECK" if zero else "PASS")
    return result,point_rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--require-complete",action="store_true")
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    summary = Counter()
    with (args.out/"integrals.tsv").open("w") as f, (args.out/"points.tsv").open("w") as g:
        writer = csv.DictWriter(f,fieldnames=FIELDS,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        points = csv.writer(g,delimiter="\t",lineterminator="\n")
        points.writerow(POINTS)
        for i,label in enumerate(channels()):
            record,probes = check(args.results,i,label)
            writer.writerow(record)
            points.writerows(probes)
            summary[record["status"]] += 1
    print(summary)
    if args.require_complete and summary != Counter(PASS=49,ZERO_CHECK=6):
        raise SystemExit("Incomplete finite-sector audit")


if __name__=="__main__":
    main()
