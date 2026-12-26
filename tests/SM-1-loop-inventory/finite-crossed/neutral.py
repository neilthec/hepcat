#!/usr/bin/env python3
"""Freshly sew neutral scattering in the other physical regions and compare with MadLoop."""
import argparse
import csv
import ctypes
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent/"finite-scattering"))
from sector import angles, ENERGY, LIMIT, weight
from host import momenta

# The independent MadLoop export takes this exact physical order.
REGIONS = "AZAZ AZAh AhAZ AhAh AhZZ ZZAh AhZh ZhAh ZhZh".split()


def write(name, values):
    with open(name+".tsv", "w") as fp:
        out = csv.writer(fp, delimiter="\t", lineterminator="\n")
        out.writerow(("process","order","cosine","weight","square"))
        for key,order,z,w,square in values:
            if not (math.isfinite(square) and square > 0):
                raise ValueError("Invalid finite neutral weight")
            out.writerow((key,order,z,w,square))


def reference(args):
    if weight(args.process) != "loop squared":
        sys.path.insert(0, str(ROOT/"tests/checks/neutral-elastic-madloop"))
        import elastic
        key = args.process
        elastic.POINTS = [(ENERGY,z) for _,z,_ in angles()]
        elastic.virtual.decays.prepare(args.madgraph.resolve(), args.ufo.resolve())
        elastic.export(key)
        folder = elastic.compile_probe(key, elastic.COUNTS["".join(sorted(key))])
        table = elastic.combine(key,folder)
        for n,z,w in angles():
            _,row,check = table[ENERGY,z]
            if not all(math.isfinite(x) and 0<=x<=1.e-8 for x in check):
                raise ValueError("Neutral elastic Born or pole check failed")
            yield key,n,z,w,(row[0]+row[3])/elastic.symmetry(key)
        return

    sys.path.insert(0, str(ROOT/"tests/checks/neutral-boson-madloop"))
    import scattering as mg
    key = args.process
    final = " ".join(key[2:]).lower()
    mg.physical.pair.four.prepare(args.madgraph.resolve(), args.ufo.resolve())
    mg.setup()
    mg.export(key, final, " ".join(key[:2]).lower(), "QED")
    counts = mg.COUNTS["".join(sorted(key))]
    folder = mg.compile_channel(key, final, counts, "MU MD MS MC MB MT ME MM MTA MW".split(),
                                mg.symmetry(key))
    typed = len(counts)==3 and bool(counts[2])
    with open("flows.csv", "w") as fp:
        trace = csv.writer(fp)
        for n,z,w in angles():
            _, rows, total = mg.probe(key, folder, ENERGY, z, trace, typed)
            if any(abs(q)+abs(p)>1.e-13 for _,q,p in rows.values()):
                raise ValueError("Uncancelled pole in MadLoop")
            yield key,n,z,w,total[0]


def host(args):
    key = args.process
    project = Path("project").resolve()
    subprocess.run([args.build/"hepcat-loop", ROOT/"models", *sorted(key), "--spinas",
                    project], check=True)
    folder = project/"integration"
    command = [sys.executable, "-B", "-u", project/"run_hosts.py", "--build", args.build,
               "--models", ROOT/"models", "--spinas", args.spinas, "--physical-order", *key,
               "--roots", str(ENERGY), "--cut", str(LIMIT), "--points", str(args.points), "--iterations", str(args.iterations),
               "--seed", str(6841+REGIONS.index(key))]
    if args.points_only:
        command.append("--build-only")
    else:
        command.extend(["--calchep",args.calchep,"--madgraph",args.madgraph])
        if args.ufo and weight(key)=="loop squared":
            command.extend(["--native-ufo", args.ufo, "--precision", args.precision])
    run = subprocess.run(command)
    for name in ("inputs.json", "rates.tsv", "native/inputs.json", "native/rates.tsv",
                 "native/madloop_status.tsv", "native/comparison.tsv"):
        if (folder/name).is_file():
            Path(name).parent.mkdir(exist_ok=True)
            shutil.copyfile(folder/name, name)
    data = json.loads(Path("inputs.json").read_text())
    if (data["legs"] != list(key) or data["channel"] != key
            or data["finite_order"]["method"] != "reconstruct"):
        raise ValueError("Incorrect physical region")
    event = ctypes.CDLL((folder/"provider/build/location").read_text().strip()).hc_event
    event.argtypes = [ctypes.POINTER(ctypes.c_double)]
    event.restype = ctypes.c_double
    for n,z,w in angles():
        yield key,n,z,w,event(momenta(data["masses"],z))
    run.check_returncode()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("host", "reference"))
    p.add_argument("process",choices=REGIONS)
    p.add_argument("--points-only",action="store_true",help="Probe the public callback without MC")
    for key in ("build", "ufo", "spinas", "calchep", "madgraph"):
        p.add_argument("--"+key, type=Path)
    p.add_argument("--points", type=int, default=40)
    p.add_argument("--iterations", type=int, default=3)
    p.add_argument("--precision", choices=("auto", "double", "quadruple"), default="auto",
                   help="MadLoop precision for the independent loop-induced survey")
    args = p.parse_args()
    if args.points < 10 or args.iterations < 3:
        p.error("Supply at least ten proposals and three iterations")
    if args.precision != "auto" and (args.mode != "host" or args.points_only or
                                      not args.ufo or weight(args.process) != "loop squared"):
        p.error("The precision choice requires a native loop-induced survey")
    if any(Path.cwd().iterdir()):
        p.error("Run from an empty, disposable work directory")
    if args.mode=="host":
        if not (args.build and args.spinas):
            p.error("Provide --build and --spinas")
        if not args.points_only and not (args.calchep and args.madgraph):
            p.error("The surveys require --calchep and --madgraph")
        if args.points_only and args.ufo:
            p.error("Use a separate reference directory for the MadLoop grid")
        write("host",host(args))
    else:
        if args.points_only or not (args.ufo and args.madgraph):
            p.error("The reference requires --ufo and --madgraph without --points-only")
        write("reference",list(reference(args)))


if __name__=="__main__":
    main()
