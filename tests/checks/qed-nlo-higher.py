#!/usr/bin/env python3
"""Compare charged NLO rates. Use independent samples for terms 2, 4 and 5."""
import argparse
import csv
import math
from pathlib import Path
import sys
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'csource/qed_nlo'))
from channels import FIVE, SIX, SEVEN, kinematics

CHARGED = [p for p in FIVE + SIX + SEVEN if p.strip("a")]


def read(files):
    for path in files:
        with path.open(newline="") as stream:
            yield from csv.DictReader(stream, delimiter="\t")


def estimates(rows):
    # Pool independent complete repeats by inverse variance. Train the
    # numerical grids separately. Count the CPU seconds of all repeats.
    if not rows:
        raise ValueError("Missing sample")
    v = [tuple(float(a[k]) for k in ("rate_pb", "error_pb", "cpu_s")) for a in rows]
    for x, err, cpu in v:
        if not all(map(math.isfinite,(x,err,cpu))) or min(err,cpu) <= 0:
            raise ValueError(f"Invalid measurement {x}, {err}, {cpu}")
    norm = sum(1 / err**2 for _,err,_ in v)
    return (sum(x/err**2 for x,err,_ in v)/norm,
            1/math.sqrt(norm), sum(t for _,_,t in v))


def hepcat(rows, process):
    energy, cut = kinematics(SimpleNamespace(mass=1., roots=None), process)
    group = [a for a in rows if a["process"] == process]
    if len(group) != 3 or {r["term"] for r in group} != {"2","4","5"}:
        raise ValueError(f"Need one each of terms 2, 4 and 5 for {process}")
    if len({r["profile"] for r in group}) != 1:
        raise ValueError("Mismatched subtraction profiles")
    for r in group:
        settings = tuple(float(r[k]) for k in ("mass","roots","angle_cut","inverse_alpha"))
        if settings != (1., energy, cut, 137.035999084) or int(r["evaluations"]) <= 0:
            raise ValueError(f"Nonbenchmark settings or empty run for {process}")
    x,e,t = zip(*(estimates([r]) for r in group))
    return sum(x), math.hypot(*e), sum(t)


def native(rows, process):
    group = [r for r in rows if r["process"] == process]
    if not group or len({r["seed"] for r in group}) != len(group):
        raise ValueError(f"Missing or repeated MadFKS sample for {process}")
    for row in group:
        if int(row["unrescued"]) or int(row.get("pole_failures",0)):
            raise ValueError(f"Unresolved MadLoop or pole check for {process}")
    return estimates(group)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("calchep","madevent","madgraph"):
        ap.add_argument("--"+name, type=Path, nargs="+", required=True)
    ap.add_argument("--process", choices=CHARGED, nargs="+", help="By default compare the reactions in the supplied data")
    ap.add_argument("--percent", type=float, default=1.,
                    help="Fractional error in percent for CPU estimates")
    args = ap.parse_args()
    if not 0 < args.percent < 100:
        ap.error("Supply a positive percentage below 100")
    a,b,c = [list(read(f)) for f in (args.calchep, args.madevent, args.madgraph)]
    if not args.process:
        found={row['process'] for row in a+b+c}
        args.process=[p for p in CHARGED if p in found]
        if not args.process or set(args.process)!=found:
            ap.error("Supply charged five-, six- or seven-point rates")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["process","method","rate_pb","error_pb","cpu_s",
                     "error_pct","target_pct","estimated_cpu_s","pull_vs_mg"])
    worst = 0.
    for l in args.process:
        mg = native(c,l)
        for name, (x,e,t) in [("n_calchep", hepcat(a,l)), ("MadEvent", hepcat(b,l)), ("MadFKS",mg)]:
            if x <= 0:
                raise ValueError(f"Nonpositive total for {l}")
            pct = 100*e/x
            pull = (x-mg[0])/math.hypot(e,mg[1])
            worst = max(worst,abs(pull))
            writer.writerow([l,name,x,e,t,pct,args.percent,t*(pct/args.percent)**2,
                             pull if name != "MadFKS" else ""])
    if worst > 5:
        raise SystemExit("A rate differs by more than five combined errors")


if __name__ == "__main__":
    main()
