#!/usr/bin/env python3
"""Integrate an inverse process through both standard generated hosts."""
import argparse
import csv
import ctypes
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent/"finite-scattering"))
from sector import angles, channels, ENERGY, LIMIT, ZERO
from host import copy_integration_records, momenta
from audit import weight
# Import the native beam convention before starting either integration.
# A mixed-version checkout must fail before it launches costly surveys.
from native_mg import NAMES, beam_polarizations
from itertools import product

# Display charge-conjugate pairs with the original order within each pair.
SOURCES = {i:label.split() for i,label in enumerate(channels())
           if label not in ZERO and sorted(label.split()[:2]) != sorted(label.split()[2:])}


def physical_beams(legs, source, helicities, run_card, compiled):
    """Audit the native beam denominator and find active MadLoop helicities."""
    card = beam_polarizations(legs)
    if not card:
        return []
    signs = {i:card["polbeam"+str(i+1)]//100 for i in range(2) if "polbeam"+str(i+1) in card}
    for idx,sign in signs.items():
        i=idx+1
        name = "polbeam"+str(i)
        value, = re.findall(r"(?im)^\s*PB"+str(i)+r"\s*=\s*(\S+)",compiled)
        if run_card.get(name)!=100*sign or float(value.upper().replace("D","E"))!=100*sign:
            raise ValueError("Unexpected native beam polarization")
    spins = {"A":(-1,1), "Z":(-1,0,1), "h":(0,)}
    for flavor in ("ne","nm","nl","Ne","Nm","Nl"):
        spins[flavor] = (-1,1)
    factor = len(spins[legs[0]])*len(spins[legs[1]])
    denom = factor*(2 if legs[2]==legs[3] else 1)
    for key,n in (("IDEN",denom),("HELAVGFACTOR",factor)):
        if not re.search(r"DATA "+key+r"/\s*"+str(n)+"/",source):
            raise ValueError("Unexpected native "+key)
    expected = list(product(*(spins[x] for x in legs)))
    configs = [tuple(map(int,row.split())) for row in helicities.splitlines() if row.strip()]
    if sorted(configs)!=expected:
        raise ValueError("MadLoop helicity table does not cover both beam spins")
    return [i for i,h in enumerate(configs,1) if all(h[j]==sign for j,sign in signs.items())]


def sample_madloop(folder, data, grid):
    """Check the original generated ordering and call the installed MadLoop routine."""
    legs = [NAMES[x] for x in data["legs"]]
    process = " ".join(legs[:2])+" > "+" ".join(legs[2:])
    kind = "QCD" if "G" in data["legs"] else "QED"
    if f"generate {process} [noborn={kind}]" not in (folder/"generate.mg5").read_text().splitlines():
        raise ValueError("Native generation request differed from the measured crossing")
    target, = (folder/"process/SubProcesses").glob("PV*")
    source = (target/"loop_matrix.f").read_text()
    record = re.search(r"Process: "+re.escape(process)+r" (?:WEIGHTED<=\d+ )?\[ noborn = "+kind+r" \]", source)
    if not record:
        raise ValueError("Wrong physical order in MadLoop's loop_matrix.f")
    Path("generated.txt").write_text(record.group()+"\n")
    # Add a standalone probe AFTER the survey. The original survey and
    # all native generated sources, settings and objects stay untouched.
    shutil.copyfile(HERE/"inverse.f", target/"inverse.f")
    (target/"inverse.mk").write_text(
        "include makefile\n"
        "inverse: inverse.o\n"
        "\t$(FC) $(FFLAGS) -o $@ inverse.o $(PROCESS) $(LINKLIBS)\n")
    with open("probe-build.log","w") as fp:
        subprocess.run(["make","-f","inverse.mk","inverse"],cwd=target,stdout=fp,
                       stderr=subprocess.STDOUT,check=True)
    model = data["model"]
    helicities, = (target/"MadLoop5_resources").glob("*HelConfigs.dat")
    study = json.loads((folder/"inputs.json").read_text())
    ids = physical_beams(data["legs"],source,helicities.read_text(),study["run_card"],
                         (folder/"process/Source/run_card.inc").read_text())
    lines = [" ".join(map(str,(len(grid),model["scale"],model["alpha_s"],len(ids))))]
    if ids:
        lines.append(" ".join(map(str,ids)))
    lines.extend(" ".join(map(str,p)) for p in grid)
    with open("probe.log","w") as fp:
        subprocess.run(["./inverse"],cwd=target,input="\n".join(lines)+"\n",text=True,
                       stdout=fp,stderr=subprocess.STDOUT,check=True)
    rows = [x.split()[1:] for x in Path("probe.log").read_text().splitlines() if x.startswith("ANSWER")]
    if len(rows)!=len(grid):
        raise ValueError("Incomplete MadLoop grid")
    selected = [x.split()[1:] for x in Path("probe.log").read_text().splitlines() if x.startswith("SELECT")]
    if len(selected)!=len(grid)*len(ids):
        raise ValueError("Missing fixed-helicity MadLoop calls")
    for j,(idx,born,square,single,double,status) in enumerate(rows,1):
        if int(idx)!=j or float(born) or not math.isfinite(float(square)) or float(square)<=0:
            raise ValueError("Invalid MadLoop point")
        if int(status)//100%10==4:
            raise ValueError("Unresolved MadLoop stability")
        raw = square
        if ids:
            pieces = selected[(j-1)*len(ids):j*len(ids)]
            for expect,(point,hel,b,v,q,r,code) in zip(ids,pieces):
                if ((int(point),int(hel))!=(j,expect) or float(b) or
                        int(code)//100%10==4 or not all(math.isfinite(float(x)) for x in (v,q,r))):
                    raise ValueError("Invalid fixed-helicity MadLoop result")
            square,single,double = (math.fsum(float(t[i]) for t in pieces) for i in (3,4,5))
            active = 2**len(beam_polarizations(data["legs"]))
            average = math.prod({"A":2,"Z":3,"h":1}.get(x,1) for x in data["legs"][:2])
            square,single,double = square/average,single/average,double/average
            if not math.isclose(square,active*float(raw),rel_tol=1e-7):
                raise ValueError("Active spin sum differs from raw average with inactive beam states")
        yield square,single,double,status,raw,len(ids)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("index",type=int,choices=sorted(SOURCES))
    for key in ("build","spinas","madgraph","calchep","ufo"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--precision", choices=("auto","double","quadruple"),default="auto",
                   help="MadLoop precision for the independent loop-induced survey")
    p.add_argument("--survey-workers",type=int,choices=range(1,5),default=1,
                   help="Pass the worker limit to the exported run_hosts.py")
    p.add_argument("--points",type=int,default=40)
    p.add_argument("--iterations",type=int,default=3)
    args = p.parse_args()
    if args.points<10 or args.iterations<3:
        p.error("Supply at least ten proposals and three iterations")
    if args.precision!="auto" and weight(SOURCES[args.index])!="loop squared":
        p.error("The precision choice requires a native loop-induced survey")
    if any(Path.cwd().iterdir()):
        p.error("Run in a fresh empty directory")
    original = SOURCES[args.index]
    legs = original[2:]+original[:2]
    run_export(args, original, legs, "CPT", 7821+args.index)


def run_export(args, original, legs, method, seed):
    """Run both public hosts and a fresh native loop-induced comparison."""
    induced = weight(original)=="loop squared"
    if induced and not (HERE/"inverse.f").is_file():
        raise FileNotFoundError(f"Missing {HERE/'inverse.f'} for the independent MadLoop point checks")
    project = Path("project").resolve()
    subprocess.run([args.build/"hepcat-loop", ROOT/"models", *original, "--spinas",project],check=True)
    command = [sys.executable,"-B","-u",project/"run_hosts.py","--build",args.build,
               "--spinas",args.spinas,"--models",ROOT/"models","--physical-order",*legs,
               "--madgraph",args.madgraph,"--calchep",args.calchep,
               "--roots",str(ENERGY),"--cut",str(LIMIT),"--seed",str(seed),
               "--points",str(getattr(args,"points",40)),"--iterations",str(getattr(args,"iterations",3))]
    if getattr(args,"survey_workers",1)>1:
        command.extend(["--survey-workers",str(args.survey_workers)])
    if induced:
        command.extend(["--native-ufo",args.ufo])
        if getattr(args,"precision","auto")!="auto":
            command.extend(["--precision",args.precision])
    status = subprocess.run(command)
    folder = project/"integration"
    copy_integration_records(folder)
    data = json.loads(Path("inputs.json").read_text())
    if data["legs"]!=legs or data["finite_order"]["method"]!=method:
        raise ValueError("Wrong physical crossing")
    grid = [momenta(data["masses"],z) for _,z,_ in angles()]
    event = ctypes.CDLL((folder/"provider/build/location").read_text().strip()).hc_event
    event.argtypes = [ctypes.POINTER(ctypes.c_double)]
    event.restype = ctypes.c_double
    with open("host.tsv","w") as fp:
        out = csv.writer(fp,delimiter="\t",lineterminator="\n")
        out.writerow(("order","cosine","weight","square"))
        for k,x in zip(angles(),grid):
            out.writerow((*k,event(x)))
    status.check_returncode()
    if induced:
        with open("direct.tsv","w") as fp:
            out = csv.writer(fp,delimiter="\t",lineterminator="\n")
            out.writerow(("order","cosine","weight","square","single","double","status","unpolarized","physical_configs"))
            for k,x in zip(angles(),sample_madloop(folder/"native",data,grid)):
                out.writerow((*k,*x))


if __name__=="__main__":
    main()
