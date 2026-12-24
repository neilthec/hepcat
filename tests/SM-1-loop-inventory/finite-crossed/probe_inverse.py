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
    return _null_components(momenta(masses,cosine),masses)


def beam_event(masses,cosine):
    """Keep the null shell after forming and undoing a beam momentum sum."""
    return _recover_beam(momenta(masses,cosine),masses)


def energy_event(masses,cosine):
    """Also make the energies sum exactly after storing them as doubles."""
    if masses[:2].count(0)!=1 or tuple(masses[2:])!=(0,0):
        raise ValueError("Need a single massive beam and two outgoing null legs")
    p = momenta(masses,cosine)
    heavy = 4 if not masses[0] else 0
    light = 4-heavy
    # Keep the massive energy fixed. Its complement simultaneously
    # determines the energy and absolute momentum of the null beam.
    e = ENERGY-p[heavy]
    bound = 2*math.ulp(max(p[0],p[4]))
    if abs(e-p[light])>bound or abs(e-p[3])>bound or e<=0:
        raise ValueError("A larger change than rounding would be needed")
    p[light],p[3],p[7] = e,e,-e
    p = _recover_beam(p,masses)
    for k in range(4):
        if Fraction(p[k])+Fraction(p[k+4])!=Fraction(p[k+8])+Fraction(p[k+12]):
            raise ValueError("Inexact four-momentum conservation in energy replay")
    return p


def _recover_beam(p,masses):
    # Round the longitudinal component to a nearby number that is
    # exactly recoverable after adding or subtracting either beam.
    beam = abs(p[3])
    trial = math.copysign((beam+abs(p[11]))-beam,p[11])
    if abs(trial-p[11])>math.ulp(beam+abs(p[11])):
        raise ValueError("Longitudinal roundoff exceeds one beam-sum ulp")
    if any(Fraction(beam+v)!=Fraction(beam)+Fraction(v) for v in (trial,-trial)):
        raise ValueError("Inexact sum of longitudinal momenta")
    p[11],p[15] = trial,-trial
    return _null_components(p,masses)


def _null_components(p,masses):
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
    if getattr(args,"beam_replay",False):
        event_kinematics = beam_event
    if getattr(args,"energy_replay",False):
        event_kinematics = energy_event
    grid = [event_kinematics(data["masses"],z) for _,z,_ in angles()]
    with open("kinematics.tsv","w") as fp:
        out = csv.writer(fp,delimiter="\t",lineterminator="\n")
        out.writerow(["order","cosine",*(f"p{i}_{k}" for i in range(1,5) for k in "Exyz")])
        for (n,z,_),p in zip(angles(),grid):
            out.writerow((n,z,*p))
    reference = build_reference(args,data)
    event = ctypes.CDLL((folder/"provider/build/location").read_text().strip()).hc_event
    event.argtypes = [ctypes.POINTER(ctypes.c_double)]
    event.restype = ctypes.c_double
    with open("points.tsv","w") as fp:
        out = csv.writer(fp,delimiter="\t",lineterminator="\n")
        out.writerow(("order","cosine","weight","spinas","square","single","double","status",
                      "unpolarized","physical_configs"))
        values = list(sample_madloop(reference,data,grid))
        if len(values)!=len(grid):
            raise ValueError("Unexpected number of external probes")
        for k,x,ref in zip(angles(),grid,values):
            out.writerow((*k,event(x),*ref))
    verify_reduction(Path("probe.log").read_text(),data["model"],4 if args.precision=="quadruple" else -1)
    result = verify_points(rows(Path("points.tsv")))
    print("Direct points only",*legs,"relative error, single pole, double pole, codes",*result)


def verify_kinematics(table,masses,expected):
    """Prevent a replay using one input convention from receiving another label."""
    grid = list(angles())
    if len(table)!=len(grid):
        raise ValueError("Incomplete momentum grid")
    for row,(n,z,_) in zip(table,grid):
        p = [float(row[f"p{i}_{k}"]) for i in range(1,5) for k in "Exyz"]
        if int(row["order"])!=n or float(row["cosine"])!=z or p!=list(expected(masses,z)):
            raise ValueError("Incorrect momentum grid for requested diagnostic")


def pair_grids(raw,data,table,mode,geometry):
    """Bind a replay to its raw physical process and unchanged SPINAS weights."""
    if not raw:
        raise ValueError("No original point grid")
    original = check_inputs(raw,data["legs"])
    for k in ("masses","model","finite_order","widths"):
        if original[k]!=data[k]:
            raise ValueError("Changed model or beam inputs for replay")
    base = rows(raw/"points.tsv")
    raw_error, *_ = verify_points(base,strict=False)
    if not complete(raw) and raw_error<=1.e-7:
        raise ValueError("Missing original result")
    settings = json.loads((raw/"native/inputs.json").read_text())
    raw_mode = settings["run_card"]["CTModeRun"]
    verify_reduction((raw/"probe.log").read_text(),data["model"],raw_mode)
    if geometry is momenta:
        if (int(raw_mode),int(mode))!=(-1,4):
            raise ValueError("Expected automatic to quadruple precision replay")
    elif raw_mode!=mode:
        raise ValueError("Precision must be unchanged when diagnosing the null shell")
    max_change = max(abs(float(t["spinas"])/float(b["spinas"])-1) for t,b in zip(table,base))
    if not max_change<=1.e-10:
        raise ValueError("Changed SPINAS weight in replay")
    return raw.parent.name,raw_error,raw_mode,max_change


def report(root,replay=False,beam=False,original=None,energy=False):
    """Report requested point probes separately from MC results."""
    if energy:
        report_file,group,geometry = "inverse-energy.tsv","energycheck",energy_event
    elif beam:
        report_file,group,geometry = "inverse-beam.tsv","beamcheck",beam_event
    elif replay:
        report_file,group,geometry = "inverse-null.tsv","nullcheck",null_event
    else:
        report_file,group,geometry = "inverse-points.tsv","point",momenta
    if original is not None:
        report_file = "inverse-precision.tsv"
    paired = replay or beam or energy or original is not None
    audit_fields = ("raw_job","raw_max_point_relative","raw_CTModeRun","max_host_change") if paired else ()
    with (root/report_file).open("w") as fp:
        out = csv.writer(fp, delimiter="\t", lineterminator="\n")
        out.writerow(("index","process","job","status","points","max_point_relative",
                      "max_single","max_double","stability_codes","CTModeRun",*audit_fields))
        for index,source in INDUCED.items():
            folder = latest(root,group,index)
            if not folder:
                continue
            legs = source[2:] + source[:2]
            label = " ".join(legs[:2])+" -> "+" ".join(legs[2:])
            key = (index,label,folder.parent.name)
            if not (folder/"points.tsv").is_file() or len(rows(folder/"points.tsv"))!=24:
                out.writerow((*key,"INCOMPLETE","","","","","","",*([""]*len(audit_fields))))
                continue
            data = check_inputs(folder,legs)
            if data["finite_order"]["method"]!="CPT" or data["finite_order"]["source"]!=source:
                raise ValueError("Unexpected stored beam transformation")
            if replay or beam or energy or (folder/"kinematics.tsv").is_file():
                verify_kinematics(rows(folder/"kinematics.tsv"),data["masses"],geometry)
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
                status = "REPLAY_AGREES" if paired else "POINTS_AGREE"
            else:
                status = "INCOMPLETE"
            evidence = ()
            if paired:
                raw = latest(original if original is not None else root,"point",index)
                evidence = pair_grids(raw,data,table,mode,geometry)
            out.writerow((*key,status,len(table),*stats,mode,*evidence))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("index",type=int,nargs="?",choices=sorted(INDUCED))
    p.add_argument("--report",type=Path,help="Summarize completed point-JOB/INDEX folders")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--original",type=Path,help="Raw directory for a fixed-precision report")
    mode.add_argument("--null-replay",action="store_true",help="Supplemental azimuth-sensitive null-shell test")
    mode.add_argument("--beam-replay",action="store_true",help="Also preserve sums with either incident beam")
    mode.add_argument("--energy-replay",action="store_true",help="Also preserve exact energy conservation for a mixed beam pair")
    p.add_argument("--precision",choices=("auto","quadruple"),default="auto")
    for key in ("build","spinas","madgraph","ufo"):
        p.add_argument("--"+key,type=Path)
    args = p.parse_args()
    if args.report:
        if args.index is not None:
            p.error("Choose a point probe or --report")
        return report(args.report,args.null_replay,args.beam_replay,args.original,args.energy_replay)
    if args.original:
        p.error("--original requires --report")
    if args.index is None or not all((args.build,args.spinas,args.madgraph,args.ufo)):
        p.error("Provide an index, --build, --spinas, --madgraph and --ufo")
    if any(Path.cwd().iterdir()):
        p.error("Run in a fresh empty directory")
    probe(args)


if __name__ == "__main__":
    main()
