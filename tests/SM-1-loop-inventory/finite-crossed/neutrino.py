"""Direct scattering with one neutrino or antineutrino and one neutral boson."""
import argparse
import csv
from itertools import product
from pathlib import Path

from inverse import run_export, weight
from audit import check_inputs, complete, latest
from match_inverse import check_rates, FIELDS


def cases():
    for flavor, incoming, outgoing in product(("ne","nm","nl"), "AZh", "AZh"):
        source = sorted([incoming,outgoing])+[flavor,flavor.capitalize()]
        for beam in source[2:]:
            yield source,[incoming,beam,outgoing,beam]


def match(root, i, kind="transfer"):
    original,legs = list(cases())[i]
    native = weight(original)=="loop squared"
    h = latest(root,kind,i)
    m = h if native else latest(root,"transferml",i)
    name = " ".join(legs[:2])+" -> "+" ".join(legs[2:])
    out = dict(index=i, process=name, host_job=h.parent.name if h else "",
               grid_job=m.parent.name if m else "")
    if not (complete(h) and complete(m)):
        out["status"] = "INCOMPLETE"
        return out
    data = check_inputs(h,legs)
    mapping = data["finite_order"]
    if (mapping["method"]!="transfer" or mapping["source"]!=original or
            mapping["bosons"]!=legs[0]+legs[2] or mapping["anti"]!=(legs[1]==original[3])):
        raise ValueError("Incorrect physical transfer")
    return check_rates(out,h,legs,data,m/"direct.tsv",native)


def repeat(root, i):
    """A second public host run at the same independent interference grid."""
    h = latest(root, "resample", i)
    if not h:
        return None
    first = latest(root, "transfer", i)
    result = match(root,i,"resample")
    if result["status"]=="INCOMPLETE":
        return result
    legs = list(cases())[i][1]
    if weight(legs)=="loop squared":
        raise ValueError("Use an independent native survey for induced rates")
    if check_inputs(first,legs)["seed"]==check_inputs(h,legs)["seed"]:
        raise ValueError("Resampling requires a different seed")
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--report",type=Path)
    mode.add_argument("--index",type=int,choices=range(54))
    for key in ("build","spinas","madgraph","calchep","ufo"):
        p.add_argument("--"+key,type=Path)
    p.add_argument("--seed",type=int,default=17331,help="First seed, incremented by index")
    p.add_argument("--points",type=int,default=40)
    p.add_argument("--iterations",type=int,default=3)
    p.add_argument("--precision",choices=("auto","quadruple"),default="auto")
    args=p.parse_args()
    if args.report:
        results = [match(args.report,i) for i in range(54)]
        repeats = [r for i in range(54) if (r:=repeat(args.report,i))]
        for file, rows in [("transfer.tsv",results),("resample.tsv",repeats)]:
            with (args.report/file).open("w") as fp:
                writer = csv.DictWriter(fp, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
    else:
        if any(Path.cwd().iterdir()):
            p.error("Run from a fresh empty directory")
        original,legs=list(cases())[args.index]
        run_export(args,original,legs,"transfer",args.seed+args.index)
