#!/usr/bin/env python3
"""Check inverse loop-induced crossings on a grid, independently of any survey."""
import argparse
import csv
import ctypes
from fractions import Fraction
import math
import json
import re
from pathlib import Path
import shutil
import subprocess
import sys

from inverse import ENERGY, LIMIT, ROOT, SOURCES, angles, momenta, sample_madloop, weight
from audit import check_inputs, complete, latest, rows, verify_grid
import native_mg

INDUCED = {i: legs for i,legs in SOURCES.items() if weight(legs) == "loop squared"}


def build_reference(args,data):
    """Compile MG's independently generated model, without integrating a cross section."""
    native = argparse.Namespace(output=Path("native"), madgraph=args.madgraph,
                                ufo=args.ufo, seed=data["seed"], points=0,
                                iterations=0, precision=args.precision)
    params = dict(data)
    native_mg.setup(native,params)
    native_mg.generate(native,params)
    native_mg.configure_scattering(native,params)
    process = native.output/"process"
    # MadEvent normally materializes default values during its survey.
    # The standalone Fortran reader needs those values uncommented.
    card = process/"Cards/MadLoopParams.dat"
    text = re.sub(r"(?m)^(#\w+\n)!",r"\1",card.read_text())
    for key,value in (("UseQPIntegrandForCutTools",".TRUE."),("WriteOutFilters",".FALSE.")):
        text,n = re.subn(r"(?m)^#"+key+"\n.*$", "#"+key+"\n"+value, text)
        if n!=1:
            raise ValueError("Missing setting "+key)
    card.write_text(text)
    target, = (process/"SubProcesses").glob("PV*")
    module = native.output/"MG/vendor/CutTools/includects/avh_olo_forcuttools.mod"
    shutil.copyfile(module,target/module.name)
    native_mg.run(["make","-j1","param_card.inc","run_card.inc","libmodel","libdhelas"],
                  process/"Source","model.log")
    native_mg.verify_model_inputs(process,params)
    # A normal MadEvent survey builds these process objects before sampling.
    # Request the same prerequisites explicitly for the standalone point grid.
    (target/"objects.mk").write_text("include makefile\nobjects: $(PROCESS)\n")
    native_mg.run(["make","-j1","-f","objects.mk","objects"],target,"objects.log")
    return native.output


def verify_reduction(log,model,mode=4):
    """Check the running coupling and precision actually read by MadLoop."""
    if mode not in (-1,4):
        raise ValueError("Expected automatic or quadruple precision")
    for k,value in (("MLReductionLib",1),("CTModeRun",mode),("UseLoopFilter","F"),
                    ("HelicityFilterLevel",0),("UseQPIntegrandForCutTools","T")):
        if not re.search(r"(?m)^ +> "+k+r"\s*=\s*"+str(value)+r"\s*$", log):
            raise ValueError("Incorrect MadLoop setting "+k)
    line, = [s for s in log.splitlines() if s.startswith("MATCHED")]
    g,mu = map(float,line.split()[1:])
    if not (math.isclose(g*g/(4*math.pi),model["alpha_s"],rel_tol=2e-14)
            and math.isclose(mu,model["scale"],rel_tol=2e-14)):
        raise ValueError("Incorrect strong coupling or renormalization scale")


def null_event(masses,cosine):
    """Retain energy and polar angle while minimizing roundoff in a null shell."""
    p = momenta(masses,cosine)
    if 0 not in masses[2:]:
        raise ValueError("An outgoing massless particle is required")
    k = 8 if masses[2]==0 else 12
    energy = Fraction(p[k])
    transverse = energy**2-Fraction(p[k+3])**2
    x = math.sqrt(float(transverse))
    while Fraction(x)**2 > transverse:
        x = math.nextafter(x,0.)
    # The azimuth is arbitrary for a spin sum. A small second transverse
    # component absorbs the rounding error of the first one. Rational
    # intermediates ensure that the correction itself is not rounded away.
    y = math.sqrt(float(transverse-Fraction(x)**2))
    if abs(transverse-Fraction(x)**2-Fraction(y)**2)>energy**2/Fraction(10**28):
        raise ValueError("Insufficient accuracy in null momentum")
    p[9],p[10],p[13],p[14] = x,y,-x,-y
    return p


def verify_points(table,strict=True):
    """Require each MadLoop value to be finite, nonexceptional and pole-free."""
    verify_grid(table)
    samples = [float(row["square"]) for row in table]
    rates = [float(row["spinas"]) for row in table]
    if any(not math.isfinite(x) or x<=0 for x in samples+rates):
        raise ValueError("Invalid loop-induced square")
    codes = {int(row["status"]) for row in table}
    if any(code<0 or code//100%10==4 for code in codes):
        raise ValueError("MadLoop stability unresolved")
    peaks = []
    for k in ("single","double"):
        poles = [abs(float(row[k])) for row in table]
        if not all(map(math.isfinite,poles)) or max(poles)>1.e-7*max(samples):
            raise ValueError("Nonzero "+k+" pole")
        peaks.append(max(poles))
    delta = max(abs(a/b-1) for a,b in zip(rates,samples))
    if strict and delta>1.e-7:
        raise ValueError(f"MadLoop relative discrepancy {delta}")
    return delta,*peaks,",".join(map(str,sorted(codes)))


def probe(args):
    original = INDUCED[args.index]
    legs = original[2:] + original[:2]
    probe_legs(args,original,legs,"CPT")


def probe_legs(args,original,legs,method):
    """Build the exported callback and an independent native probe for this crossing."""
    project = Path("project").resolve()
    subprocess.run([args.build/"hepcat-loop",ROOT/"models",*original,"--spinas",project],check=True)
    subprocess.run([sys.executable,"-B",project/"run_hosts.py","--build-only",
                    "--physical-order",*legs,"--build",args.build,"--models",ROOT/"models",
                    "--spinas",args.spinas,"--roots",str(ENERGY),"--cut",str(LIMIT)],check=True)
    folder = project/"integration"
    data = check_inputs(folder,legs)
    if data["finite_order"]["method"]!=method or data["finite_order"]["source"]!=original:
        raise ValueError("Unexpected beam transformation")
    shutil.copyfile(folder/"inputs.json","inputs.json")
    event_kinematics = null_event if args.null_replay else momenta
    grid = [event_kinematics(data["masses"],z) for _,z,_ in angles()]
    with open("kinematics.tsv","w") as fp:
        out = csv.writer(fp,delimiter="\t",lineterminator="\n")
        out.writerow(["order","cosine",*(f"p{i}_{k}" for i in range(1,5) for k in "Exyz")])
        for (n,z,_),p in zip(angles(),grid,strict=True):
            out.writerow((n,z,*p))
    reference = build_reference(args,data)
    event = ctypes.CDLL((folder/"provider/build/location").read_text().strip()).hc_event
    event.argtypes = [ctypes.POINTER(ctypes.c_double)]
    event.restype = ctypes.c_double
    with open("points.tsv","w") as fp:
        out = csv.writer(fp,delimiter="\t",lineterminator="\n")
        out.writerow(("order","cosine","weight","spinas","square","single","double","status",
                      "unpolarized","physical_configs"))
        for k,x,ref in zip(angles(),grid,sample_madloop(reference,data,grid),strict=True):
            out.writerow((*k,event(x),*ref))
    verify_reduction(Path("probe.log").read_text(),data["model"],4 if args.precision=="quadruple" else -1)
    result = verify_points(rows(Path("points.tsv")))
    print("Direct points only",*legs,"relative error, single pole, double pole, codes",*result)


def report(root,replay=False):
    """Report requested point probes separately from MC results."""
    report_file = "inverse-null.tsv" if replay else "inverse-points.tsv"
    with (root/report_file).open("w") as fp:
        out = csv.writer(fp, delimiter="\t", lineterminator="\n")
        out.writerow(("index","process","job","status","points","max_point_relative",
                      "max_single","max_double","stability_codes","CTModeRun"))
        for index,source in INDUCED.items():
            folder = latest(root,"nullcheck" if replay else "point",index)
            if not folder:
                continue
            legs = source[2:] + source[:2]
            label = " ".join(legs[:2])+" -> "+" ".join(legs[2:])
            key = (index,label,folder.parent.name)
            if not (folder/"points.tsv").is_file() or len(rows(folder/"points.tsv"))!=24:
                out.writerow((*key,"INCOMPLETE","","","","","",""))
                continue
            data = check_inputs(folder,legs)
            reference = json.loads((folder/"native/inputs.json").read_text())
            if any(reference[k]!=data[k] for k in ("masses","model","legs","widths")):
                raise ValueError("Inconsistent direct inputs")
            mode = reference["run_card"]["CTModeRun"]
            verify_reduction((folder/"probe.log").read_text(),data["model"],mode)
            table = rows(folder/"points.tsv")
            stats = verify_points(table,strict=False)
            if stats[0]>1.e-7:
                status = "POINT_REVIEW"
            elif complete(folder):
                status = "REPLAY_AGREES" if replay else "POINTS_AGREE"
            else:
                status = "INCOMPLETE"
            out.writerow((*key,status,len(table),*stats,mode))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("index",type=int,nargs="?",choices=sorted(INDUCED))
    p.add_argument("--report",type=Path,help="Summarize completed point-JOB/INDEX folders")
    p.add_argument("--null-replay",action="store_true",help="Supplemental azimuth-sensitive null-shell test")
    p.add_argument("--precision",choices=("auto","quadruple"),default="auto")
    for key in ("build","spinas","madgraph","ufo"):
        p.add_argument("--"+key,type=Path)
    args = p.parse_args()
    if args.report:
        if args.index is not None:
            p.error("Choose a point probe or --report")
        return report(args.report,args.null_replay)
    if args.index is None or not all((args.build,args.spinas,args.madgraph,args.ufo)):
        p.error("Provide an index, --build, --spinas, --madgraph and --ufo")
    if any(Path.cwd().iterdir()):
        p.error("Run in a fresh empty directory")
    probe(args)


if __name__ == "__main__":
    main()
