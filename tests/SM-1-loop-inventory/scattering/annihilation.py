"""Run fermion annihilation into electroweak bosons in the public SPINAS hosts.

Rows use the index of the reverse process in radiation-rates.tsv. Generate
the two-body project from the model, never from results in that table.
"""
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


def conjugate(x):
    if x in ("A", "Z", "h"):
        return x
    if x.startswith("W"):
        return {"W+": "W-", "W-": "W+"}[x]
    return x[0].swapcase()+x[1:]


def catalog():
    rows = {}
    with (HERE.parent/"radiation-rates.tsv").open() as file:
        for row in csv.DictReader(file, delimiter="\t"):
            if row["group"]!="bosonpair":
                continue
            source = row["process"].replace(" -> ", " ").split()
            target = [conjugate(x) for x in source[2:]+source[:2]]
            if target[0][0].isupper():
                target[:2] = target[1::-1]
            rows[int(row["index"])] = (row["incoming_family"].split(), source, target)
    if len(rows)!=102 or len({tuple(t) for _,_,t in rows.values()})!=102:
        raise ValueError("The reverse boson-pair inventory changed")
    return rows


def checks(folder, data):
    lib = ctypes.CDLL((folder/"provider/build/location").read_text().strip())
    ptr = ctypes.POINTER(ctypes.c_double)
    lib.hc_coefficients.argtypes = [ctypes.c_double, ptr]
    lib.hc_radiation_check.argtypes = [ctypes.c_double]*4+[ctypes.c_int,ptr]
    with Path("probe.tsv").open("w") as stream:
        write = csv.writer(stream, delimiter="\t", lineterminator="\n").writerow
        write(["cosine","boson","born","virtual_pole","real_pole","real","soft","real_over_soft"])
        for z in (-.4,.3):
            coeff = (ctypes.c_double*7)()
            if lib.hc_coefficients(z,coeff):
                raise ValueError("Virtual callback failed")
            for boson in (["A","G"] if data["real_gluon"] else ["A"]):
                real = (ctypes.c_double*3)()
                if lib.hc_radiation_check(z,1.e-6,.32,1.78,int(boson=="G"),real):
                    raise ValueError("Radiation callback failed")
                ratio = real[0]/real[1]
                write([z,boson,coeff[0],coeff[2],coeff[4],real[0],real[1],ratio])
                if not (coeff[0]>0 and abs(coeff[2]+coeff[4])<1e-7*coeff[0]
                        and math.isfinite(ratio) and abs(ratio-1)<5e-4):
                    raise ValueError(f"Check pole cancellation and soft limit at {z} with {boson}")


def run(args):
    labels, source, target = catalog()[args.index]
    project = Path("project").resolve()
    subprocess.run([args.build/"hepcat-loop",ROOT/"models",*labels,"--spinas",project],check=True)
    if json.loads((project/"integration.json").read_text())["legs"]!=source:
        raise ValueError("Wrong source order")
    cmd = [sys.executable,"-B","-u",project/"run_hosts.py","--build",args.build,
           "--spinas",args.spinas,"--models",ROOT/"models","--physical-order",*target,
           "--madgraph",args.madgraph,"--calchep",args.calchep,
           "--roots","500","--cut",".8","--seed",str(21301+args.index),
           "--radiation-samples",str(args.samples),"--points",str(args.points),"--iterations","3"]
    if args.ufo:
        cmd.extend(["--native-ufo",args.ufo,"--reference-points",str(args.angles),
                    "--reference-samples",str(args.reference_samples)])
    status = subprocess.run(cmd)
    folder = project/"integration"
    for name in ("inputs.json","rates.tsv","components.tsv","native/virtual.csv","native/points.tsv",
                 "native/integrand.csv","native/rates.tsv","native/comparison.tsv",
                 "native/source-virtual.csv","native/real.tsv","native/sampling.json"):
        if (folder/name).is_file():
            Path(name).parent.mkdir(exist_ok=True)
            shutil.copyfile(folder/name,name)
    status.check_returncode()
    data = json.loads(Path("inputs.json").read_text())
    if data["legs"]!=target or data["boson_inverse"]["source"]!=source:
        raise ValueError("Unexpected physical process")
    checks(folder,data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index",nargs="?",type=int)
    parser.add_argument("--list",action="store_true")
    for label in ("build","spinas","madgraph","calchep","ufo"):
        parser.add_argument("--"+label,type=Path)
    parser.add_argument("--points",type=int,default=24)
    parser.add_argument("--samples",type=int,default=32)
    parser.add_argument("--angles",type=int,default=16)
    parser.add_argument("--reference-samples",type=int,default=1024)
    args = parser.parse_args()
    if args.list:
        for i,(_,source,target) in catalog().items():
            print(i,*target[:2],"->",*target[2:])
    elif args.index is None or not all([args.build,args.spinas,args.madgraph,args.calchep]):
        parser.error("Specify index, --build, --spinas, --madgraph and --calchep")
    else:
        run(args)
