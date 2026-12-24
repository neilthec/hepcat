#!/usr/bin/env python3
"""Spacelike neutral lepton currents in both public hosts and standalone MadLoop."""
import argparse
import csv
from itertools import product
import math
from pathlib import Path
import sys

from inverse import run_export,ROOT,angles,ENERGY,NAMES
from sector import NEUTRINOS,channels
from audit import check_inputs,complete,latest,rows
from match_inverse import check_rates,FIELDS


def reactions():
    for label in channels():
        original = label.split()
        if not all(x.lower() in NEUTRINOS for x in original):
            continue
        for x,y in product(original[:2],original[2:]):
            if x.lower()!=y.lower() or x==y:
                yield original,[x,y,x,y]


CASES = tuple(reactions())


def direct(args,legs):
    # Generate the physical beams in the requested order. The EW shifts
    # below are the independent reference implementation used for pair
    # production, with the mass counterterm differentiated in BOTH poles.
    sys.path.insert(0,str(ROOT/"tests/checks/neutrino-boson-madloop"))
    import virtual as v
    name = "elastic"
    pair = " ".join(NAMES[x] for x in legs[:2])
    v.decays.prepare(args.madgraph.resolve(),args.ufo.resolve())
    v.physical.pair.generate(name,["import model FullDecays-full",
        f"generate {pair} > {pair} QED=2 QCD=0 [virt=QED]"])
    same = legs[0]==legs[1]
    divisor = 2 if same else 1
    counts = ("2 Born, 84(+4) loops, 34 R2, 0 UV" if same else
              "1 Born, 42(+2) loops, 17 R2, 0 UV")
    folder = v.compile_orders(name,counts,pair,pair,4*divisor,16)
    cfg = v.matching_card("nu","ne")  # no generation permutation
    expected = [0.,0.,0.,0.,cfg["MZ"],cfg["MW"],cfg["MH"],cfg["MU_R"]]
    points = [(ENERGY,z) for _,z,_ in angles()]
    raw = v.read_orders(name,folder,Path("virtual.raw"),cfg,points,expected,
                        set(product((-1,1),repeat=4)),1)
    active = tuple(-1 if x.islower() else 1 for x in legs)
    a,b = (x.lower() for x in legs[:2])
    prefactor,_,dZ = v.portal.universal()
    coupling = prefactor + v.portal.neutrino_field(a) + v.portal.neutrino_field(b)
    g = v.weak.e/(2*v.weak.sw*v.weak.cw)
    with open("direct.tsv","w") as fp:
        out = csv.writer(fp,delimiter="\t",lineterminator="\n")
        out.writerow(("order","cosine","weight","square","born","bare","shift",
                      "single","double","beams","configs"))
        for n,z,w in angles():
            spins = raw[ENERGY,z]
            B,V,P,D = spins[active]
            if (not B>0 or D or any(max(map(abs,row))>1.e-20*B
                                    for h,row in spins.items() if h!=active)):
                raise ValueError("Invalid active neutrino helicity or double pole")
            s = ENERGY**2
            t,u = -s*(1-z)/2,-s*(1+z)/2
            dt,du = 1/(t-v.weak.z),1/(u-v.weak.z) if same else 0
            # Same-sign spinors contract to 2s, opposite signs to 2u.
            # The Fermi sign compensates the sign of the exchanged bracket.
            norm = s if active[0]==active[1] else u
            born = float((2*norm*g*g*(dt+du))**2/divisor)
            shift = coupling + dZ*((dt*dt+du*du)/(dt+du))
            dp,dv = v.shifts.as_floats(shift,1)
            pole = abs(P+2*B*dp)
            full = B+V.real+2*B*dv
            if (not full>0 or not math.isfinite(full) or
                    max(abs(B-born),pole)>1.e-9*B):
                raise ValueError(f"Born or pole mismatch at {z}: {B}, {born}, {pole}")
            out.writerow((n,z,w,full,B,V.real,2*B*dv,pole,abs(D),pair, len(spins)))


def match(root,i):
    original,legs = CASES[i]
    x,y = legs[:2]
    h = latest(root,"neuscat",i)
    m = latest(root,"neumg",i)
    out = dict(index=i,process=f"{x} {y} -> {x} {y}",host_job=h.parent.name if h else "",
               grid_job=m.parent.name if m else "")
    if not (complete(h) and complete(m)):
        out["status"]="INCOMPLETE"
        return out
    data = check_inputs(h,legs)
    like = x.islower()==y.islower()
    if data["finite_order"]!=dict(source=original,method="neutral_transfer",like=like,nu_pair_sign=1):
        raise ValueError("Wrong neutrino crossing")
    reference = rows(m/"direct.tsv")
    for row in reference:
        if (row["beams"]!=NAMES[x]+" "+NAMES[y] or int(row["configs"])!=16 or
                float(row["double"]) or float(row["single"])>1.e-9*float(row["born"]) or
                not math.isclose(float(row["square"]),math.fsum(float(row[k])
                      for k in ("born","bare","shift")),rel_tol=1.e-12)):
            raise ValueError("Wrong native reaction, helicities, subtraction or pole")
    out["max_single"] = max(float(row["single"]) for row in reference)
    out["max_double"] = 0
    out["active_configs"] = 1
    return check_rates(out,h,legs,data,m/"direct.tsv",False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="operation",required=True)
    for op in ("run","direct"):
        job = sub.add_parser(op)
        job.add_argument("index",type=int,choices=range(len(CASES)))
        for key in (("build","spinas","calchep","madgraph") if op=="run" else ("madgraph","ufo")):
            job.add_argument("--"+key,type=Path,required=True)
    audit = sub.add_parser("audit")
    audit.add_argument("root",type=Path)
    audit.add_argument("--require-complete",action="store_true")
    args = p.parse_args()
    if args.operation!="audit":
        if any(Path.cwd().iterdir()):
            p.error("Run in a fresh empty directory")
        original,legs = CASES[args.index]
        if args.operation=="direct":
            direct(args,legs)
            return
        run_export(args,original,legs,"neutral_transfer",6621+args.index)
        kind = "like" if legs[0].islower()==legs[1].islower() else "unlike"
        prefix = ".".join([*sorted(original[::2]),kind])
        for term,ext in product(("born","loop"),("wl","tex")):
            formula = Path("project/scattering")/f"{prefix}.{term}.{ext}"
            text = formula.read_text()
            if not text.strip() or ext=="wl" and "LoopCosTheta" not in text:
                raise ValueError("Missing symbolic physical-region formula")
        return
    results = [match(args.root,i) for i in range(len(CASES))]
    with (args.root/"neuscat.tsv").open("w") as fp:
        writer = csv.DictWriter(fp,fieldnames=FIELDS,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    if args.require_complete and any(x["status"]!="PASS" for x in results):
        raise SystemExit("Unfinished neutrino comparisons")


if __name__=="__main__":
    main()
