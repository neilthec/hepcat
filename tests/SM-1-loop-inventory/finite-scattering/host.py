#!/usr/bin/env python3
"""Run both standard HEPCAT integrations and probe their exported event weight."""
import argparse
import csv
import ctypes
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

from sector import channels, ENERGY, HERE, LIMIT, angles

ROOT = HERE.parents[2]


def copy_integration_records(folder, destination=Path(".")):
    """Retain the small records produced by run_hosts.py, even on a partial run."""
    for name in ("inputs.json", "rates.tsv", "native/inputs.json", "native/rates.tsv",
                 "native/madloop_status.tsv", "native/comparison.tsv", "native/generate.mg5"):
        source = folder/name
        if source.is_file():
            target = destination/name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)


def momenta(masses, cosine):
    def pair(m, n, z):
        e = (ENERGY**2 + (m-n)*(m+n)) / (2*ENERGY)
        p = math.sqrt((e-m)*(e+m))
        x = p*math.sqrt((1-z)*(1+z))
        return [e,x,0,p*z,ENERGY-e,-x,0,-p*z]
    a,b,c,d = masses
    return (ctypes.c_double*16)(*pair(a,b,1), *pair(c,d,cosine))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("index", type=int, choices=range(49))
    p.add_argument("directory", type=Path)
    for k in ("build", "calchep", "madgraph", "spinas"):
        p.add_argument("--"+k, type=Path, required=True)
    p.add_argument("--points-only",action="store_true",help="Build the public callback and run its grid without MC")
    p.add_argument("--points", type=int, default=64)
    p.add_argument("--iterations", type=int, default=4)
    p.add_argument("--seed", type=int, default=16801)
    args = p.parse_args()
    legs = channels()[args.index].split()
    d = args.directory.resolve()
    if d.exists():
        p.error("Use a fresh export directory")
    subprocess.run([args.build/"hepcat-loop", ROOT/"models", *legs, "--spinas",d],check=True)
    data = json.loads((d/"integration.json").read_text())
    if data["legs"] != legs or data.get("radiation") or data["status"] != "available":
        raise ValueError(data)
    command = [sys.executable,"-B",d/"run_hosts.py","--build",args.build,
                    "--models",ROOT/"models","--spinas",args.spinas,
                    "--calchep",args.calchep,"--madgraph",args.madgraph,
                    "--points",str(args.points),"--iterations",str(args.iterations),
                    "--seed",str(args.seed+args.index),"--cut",str(LIMIT),"--roots",str(ENERGY)]
    if args.points_only:
        command.append("--build-only")
    subprocess.run(command,check=True)
    # Probe the same compiled callback that the two surveys load.
    folder = d/"integration"
    lib = ctypes.CDLL((folder/"provider/build/location").read_text())
    event = lib.hc_event
    event.argtypes = [ctypes.POINTER(ctypes.c_double)]
    event.restype = ctypes.c_double
    with (folder/"finite.tsv").open("w") as fp:
        writer = csv.writer(fp,delimiter="\t",lineterminator="\n")
        writer.writerow(("order","cosine","weight","square"))
        for order,z,w in angles():
            val = event(momenta(data["masses"],z))
            if not math.isfinite(val):
                raise ValueError(z)
            writer.writerow((order,z,w,val))


if __name__=="__main__":
    main()
