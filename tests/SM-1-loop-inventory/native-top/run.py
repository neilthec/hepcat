#!/usr/bin/env python3
"""Native MG5_aMC fixed-order QCD integration for tagged photon-fusion pairs."""

import argparse
import csv
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
# MG5_aMC 3.8.1 alfas_functions.f uses 91.188 for the input alpha_s scale
# irrespective of the Z mass. Use the model Z mass and invert its native running.
MU = 80.385/math.sqrt(1-.474**2)
ALPHA_S = 1.117**2/(4*math.pi)
MASS = {"t":172.5, "b":4.2, "c":1.3, "s":.095, "d":.00470, "u":.00216}
# This equivalence is specific to the requested gamma gamma QCD term.
# There is no charged-current exchange or closed flavour trace here.
FIELD = dict(t="t", b="b", c="c", s="b", d="b", u="c")
PDG = {q:i for i,q in enumerate("duscbt",1)}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def run(cmd, cwd, log):
    with log.open("w") as output:
        subprocess.run(cmd, cwd=cwd, check=True, stdout=output, stderr=subprocess.STDOUT)


def export(q, prefix=""):
    target = Path(prefix + "aa" + q)
    check(not target.exists(), f"{target} already exists")
    card = target.with_suffix(".mg5")
    field = FIELD[q]
    ufo = "loop_sm-c_mass" if field == "c" else "loop_sm"
    card.write_text(f"""set automatic_html_opening False
set nb_core 1
set run_mode 0
set notification_center False
set auto_update 0
set output_dependencies external
set ninja None
set collier None
import model {ufo}
generate a a > {field} {field}~ [QCD]
output {target}
quit
""")
    log = target.with_suffix(".export.log")
    run(["MG/bin/mg5_aMC", "-s", card], ".", log)
    check((target/"bin/calculate_xsect").is_file(), f"Incomplete export. See {log}")
    return target


def strong_input(folder):
    """Match the physical coupling through MG's own interpolated running."""
    probe = folder/"alpha.f"
    probe.write_text("""      program probe
      implicit none
      include 'alfas.inc'
      real*8 value,alphas,mu
      external alphas
      nloop=2
      read(*,*) asmz,mu
      value=alphas(mu)
      write(*,*) value
      end
""")
    subprocess.run(["gfortran", "-ISource", "Source/alfas_functions.f",
                    probe.name, "-o", "alpha"], cwd=folder, check=True)
    a = ALPHA_S
    for _ in range(8):
        line = subprocess.check_output(["./alpha"], cwd=folder, text=True,
                                       input=f"{a} {MU}\n").splitlines()[-1]
        actual = float(line)
        if abs(actual - ALPHA_S) < 1.e-15:
            return a
        a += ALPHA_S - actual
    raise ValueError("Could not match the MadFKS alpha_s interpolation")


def settings(folder, seed, samples, field=None):
    cards = folder/"Cards"
    param = cards/"param_card.dat"
    values = dict(aEWM1=4*math.pi/.31333**2, aS=strong_input(folder),
                  MT=MASS["t"], MB=MASS["b"], MH=125.,
                  MZ=80.385/math.sqrt(1-.474**2),
                  Gf=.31333**2/(4*math.sqrt(2)*.474**2*80.385**2))
    target = folder.name[-1]
    values["M"+(field or FIELD[target]).upper()] = MASS[target]
    for q in MASS:
        if 'M'+q.upper() in values:
            values['ym'+q] = MASS[q]
    text = param.read_text()
    for key, val in values.items():
        text, n = re.subn(r"(?m)^([ \t]*\d+\s+)\S+(\s+# " + key + r"\b[^\n]*)",
                          lambda m: m[1] + f"{val:.16e}" + m[2], text)
        check(n == 1, f"Cannot set {key} in {param}")
    text = re.sub(r"(?im)^(decay\s+\d+\s+)\S+", r"\g<1>0.0", text)
    param.write_text(text)
    integration_settings(folder, seed, samples)


def integration_settings(folder, seed, samples):
    """Configure a fixed CM run independently of the exported UFO inputs."""
    cards = folder/"Cards"
    shutil.copyfile(HERE/"tagged.f", cards/"tagged.f")
    config = dict(iseed=seed,lpp1=0,lpp2=0,ebeam1=250.,ebeam2=250.,
                  req_acc_fo=-1.,npoints_fo_grid=1024,niters_fo_grid=3,
                  npoints_fo=samples,niters_fo=4,photons_from_lepton=False,
                  ptj=0.,ptgmin=0.,rphreco=0.,r0gamma=0.,
                  fixed_ren_scale=True,fixed_fac_scale=True,
                  mur_ref_fixed=MU,muf_ref_fixed=MU,reweight_scale=False,
                  custom_fcts=[str((cards/"tagged.f").resolve())])
    path = cards/"run_card.dat"
    text = path.read_text()
    for key, val in config.items():
        text, n = re.subn(r"(?im)^[ \t]*[^!#=\n]+(=[ \t]*" + key + r"\b)",
                          lambda m: f" {val} " + m[1], text)
        check(n == 1, f"Cannot set {key} in {path}")
    path.write_text(text + f"\n True = fixed_qes_scale\n {MU} = qes_ref_fixed\n")
    with (cards/"amcatnlo_configuration.txt").open("a") as f:
        f.write("\nnb_core = 1\nrun_mode = 0\nauto_update = 0\nautomatic_html_opening = False\n")
    for card, field, value in [("MadLoopParams.dat","MLReductionLib",1),
                                ("FKS_params.dat","NHelForMCoverHels",-1)]:
        path = cards/card
        text, n = re.subn(r"(?m)^#"+field+r"\n.*$", f"#{field}\n{value}", path.read_text())
        check(n == 1, f"Cannot set {field} in {path}")
        path.write_text(text)


def integrate(folder):
    log = folder.with_suffix(".xsect.log")
    start = time.monotonic()
    cmd = ["bin/calculate_xsect","NLO","-f","--nb_core=1"]
    run(cmd, folder, log)
    if "Run complete" not in log.read_text():
        check("Poles do not cancel, run cannot continue" in log.read_text(),
              f"Integration failed. See {log}")
        return False
    print(f"{folder} took {time.monotonic()-start:.1f} s", flush=True)
    return True


def stable_replay(folder):
    """Rationalize 1-v only in the two massive eikonal logarithms."""
    path = folder/"SubProcesses/fks_singular.f"
    text = path.read_text()
    for old,new in [
        ("          xi0=1/vij*log((1+vij)/(1-vij))",
         """          xi0=2d0/vij*log((1d0+vij)*kikj/
     $                          (pmass(n)*pmass(m)))"""),
        ("                    soft_fact=0.5d0*1/vij*log((1+vij)/(1-vij))",
         """                    soft_fact=log((1d0+vij)*kikj/
     $                          (pmass(n)*pmass(m)))/vij""")]:
        check(text.count("\n"+old+"\n") == 1, f"Unexpected log in {path}")
        text = text.replace("\n"+old+"\n","\n"+new+"\n")
    path.write_text(text)


def resolve_dead_cone(folder, exponent=13):
    """Narrow the *technical* angular strip in massive FSR only."""
    path = folder/"SubProcesses/genps_fks.f"
    text = path.read_text()
    start = text.index("      subroutine generate_momenta_massive_final")
    end = text.index("\n      end\n",start)
    section = text[start:end]
    check(section.count("parameter (ctiny=5d-7)") == 1, "Unexpected massive cut")
    section = section.replace("parameter (ctiny=5d-7)",f"parameter (ctiny=5d-{exponent+1})")
    # Same triangle for the emission angle, evaluated without subtracting
    # nearly equal squares or taking sqrt(1-cos(theta_i)^2) near the axis.
    a = section.index("      if(xi_i_fks.lt.qtiny)then")
    b = section.index("      cosphi_i_fks=cos(phi_i_fks)",a)
    section = section[:a]+"""      costh_i_fks=(x3len_i_fks+x3len_j_fks*y_ij_fks)/
     &             x3len_fks_mother
      sinth_i_fks=sqrt(1d0-y_ij_fks**2)*x3len_j_fks/
     &             x3len_fks_mother
""" + section[b:]
    path.write_text(text[:start]+section+text[end:])
    path = folder/"SubProcesses/fks_singular.f"
    text = path.read_text()
    for old,new in [
        ("      if (1d0-y_ij_fks.lt.tiny)then",
         "      if (1d0-y_ij_fks.lt.tiny.and.pmass(j_fks).eq.0d0)then"),
        ("      if (1d0-y_ij_fks.lt.tiny)softcol=2",
         """      if (1d0-y_ij_fks.lt.tiny.and.pmass(j_fks).eq.0d0)
     $    softcol=2""")]:
        check(text.count("\n"+old+"\n") == 1, f"Unexpected angular floor in {path}")
        text = text.replace("\n"+old+"\n","\n"+new+"\n")
    path.write_text(text)
    path = folder/"SubProcesses/fks_Sij.f"
    text = path.read_text()
    check(text.count("setsijzero=setsijzero.or.angle.lt.vtiny") == 1, "Unexpected Sij")
    path.write_text(text.replace("setsijzero=setsijzero.or.angle.lt.vtiny",
                                 "setsijzero=setsijzero.or.angle.lt.1d-15"))


def check_variant(folder, variant):
    """Do not label modified subtraction or phase space as a stock result."""
    check(variant in {"stock", "stable", "resolved", "scan"}, "Unknown replay mode")
    names = ("fks_singular.f", "fks_Sij.f", "genps_fks.f")
    with tempfile.TemporaryDirectory(dir=folder) as work:
        tree = Path(work)
        (tree/"SubProcesses").mkdir()
        for name in names:
            shutil.copyfile(Path("MG/Template/NLO/SubProcesses")/name,
                            tree/"SubProcesses"/name)
        if variant != "stock":
            stable_replay(tree)
        if variant in {"resolved", "scan"}:
            resolve_dead_cone(tree, 13 if variant == "resolved" else 12)
        for name in names:
            check((tree/"SubProcesses"/name).read_bytes() ==
                  (folder/"SubProcesses"/name).read_bytes(),
                  f"{name} does not match the declared {variant} run")


def audit(folder, seed, samples, variant, stock_pole_pass):
    """Reject altered inputs and unrescued points. Keep the signed integral."""
    check_variant(folder, variant)
    q = folder.name[-1]
    field = FIELD[q]
    run_dir = sorted((folder/"Events").glob("run_*"))[-1]
    banner, = run_dir.glob("*_banner.txt")
    banner = banner.read_text()
    check(f"generate a a > {field} {field}~ [QCD]" in banner, "Unexpected process")
    check("VERSION 3.8.1" in banner, "Unverified MG version")
    for key, val in dict(iseed=seed, npoints_fo=samples, niters_fo=4, npoints_fo_grid=1024,
                         niters_fo_grid=3, lpp1=0, lpp2=0, ebeam1=250., ebeam2=250.,
                         ptj=0., ptgmin=0., photons_from_lepton=False, fixed_ren_scale=True,
                         fixed_fac_scale=True, fixed_qes_scale=True, mur_ref_fixed=MU,
                         muf_ref_fixed=MU, qes_ref_fixed=MU).items():
        pattern = rf"(?im)^\s*{re.escape(str(val))}\s*=\s*{key}\b"
        check(re.search(pattern, banner), f"Unexpected {key} in {run_dir}")
    sub = folder/"SubProcesses"
    check("call amcatnlo_fastjetppgenkt(" in (sub/"dummy_fct.f").read_text().lower(),
          "The custom anti-kT measurement was not linked")
    check((folder/"Cards/tagged.f").read_bytes() == (HERE/"tagged.f").read_bytes(),
          "Unexpected user cuts")
    proc, = sub.glob("P0_*")
    fks = (proc/"fks_info.inc").read_text()
    for suffix, legs in (("I", [5,5]), ("J", [3,4])):
        data = re.search(rf"DATA FKS_{suffix}_D\s*/([^/]+)/",fks)
        check(data and list(map(int,data[1].split(","))) == legs, "Unexpected FKS sectors")
    pole = (proc/"check_poles.log").read_text()
    soft = (proc/"test_ME.log").read_text()
    check(re.search(r"PASSING THE CHECK\s+20\b",pole) and
          re.search(r"FAILING THE CHECK\s+0\b",pole), "MadFKS pole failure")
    trials = re.findall(r"Sum of all orders:\s+Soft test\s+(\d+) PASSED\. "
                        r"Fraction of failures: ([0-9.]+)",soft)
    check([sector for sector,_ in trials] == ["1","2"], "Soft limit failure")
    check(len(re.findall(r"Split-order\s+2:.*Soft test\s+\d+ PASSED\.",soft)) == 2,
          "Split-order soft limit failure")
    mint, = proc.glob("all_G*/log_MINT1.txt")
    log = mint.read_text()

    def get(key):
        match = re.search(r"(?im)^\s*" + re.escape(key) + r"\s+(\S+)", log)
        check(match, f"Missing {key} in {mint}")
        return float(match[1])

    check("No PDF is used" in log and "SPLIT TYPE USED: T F" in log, "PDF or splitting")
    check(re.search(r"MLReductionLib\s*=\s*1\s",log) and
          re.search(r"NHelForMCoverHels\s*=\s*-1\s",log) and
          re.search(r"SelectedContributionTypes\s*=\s*All\s",log) and
          re.search(r"VetoedContributionTypes\s*=\s*None\s",log),
          "Unexpected virtual settings or restricted contributions")
    check(get("Renormalization scale fixed @") == MU, "Unexpected scale")
    check(get("mdl_M" + field.upper() + " =") == MASS[q], "Unexpected quark mass")
    ew_inv = get("aEWM1 =")
    strong = get("alpha_s value used for the virtuals is (for the first PS point):")
    # The native param_card converter uses seven significant digits.
    check(math.isclose(ew_inv, 4*math.pi/.31333**2, rel_tol=3.e-8) and
          math.isclose(strong, ALPHA_S, rel_tol=1.e-8), "Wrong couplings")
    for particle in "TZWH":
        check(get("mdl_W"+particle+" =") == 0., "Nonzero width")
    tried = int(get("Total points tried:"))
    rescued = int(get("Unstable PS point (and rescued):"))
    exceptional = int(get("Exceptional PS point (unstable and not rescued):"))
    check(tried > 0 and exceptional == 0 and
          int(get("Stable PS point:"))+rescued == tried, "Inspect MadLoop stability")
    row = (run_dir/"res_1.txt").read_text().strip().splitlines()[-1].split()
    value, error = float(row[0]), float(row[2])
    check(math.isfinite(value) and math.isfinite(error) and error > 0,
          "Invalid signed cross section or uncertainty")
    return dict(flavour=q, ufo_field=field, mass_GeV=MASS[q], seed=seed, points=samples,
                iterations=4, mu_GeV=MU, aEWM1=ew_inv, alpha_s=strong, pole_pass=20,
                soft_pass=2, madloop_calls=tried, rescued=rescued, exceptional=exceptional,
                signed_pb=value, error_pb=error, variant=variant,
                stock_pole_pass=stock_pole_pass, soft_fail_fraction1=trials[0][1],
                soft_fail_fraction2=trials[1][1])


def failure(q, pole, soft):
    passed = int(re.search(r"PASSING THE CHECK\s+(\d+)", pole)[1])
    failed = int(re.search(r"FAILING THE CHECK\s+(\d+)", pole)[1])
    check(passed + failed == 20 and failed > 0, "Missing failed-pole evidence")
    pairs = re.findall(r"SINGLE POLE:\s+MadFKS:\s+(\S+)\s+OLP:\s+(\S+)",pole)
    check(pairs, "Missing examples of single poles")
    fractions = re.findall(r"Sum of all orders:.*Fraction of failures: ([0-9.]+)",soft)
    check(len(fractions)==2, "Missing soft-limit tests")
    return dict(flavour=q, ufo_field=FIELD[q], mass_GeV=MASS[q], passed=passed, failed=failed,
                first_madfks_single=pairs[0][0], first_madloop_single=pairs[0][1],
                nonfinite_madfks=sum(not math.isfinite(float(x)) for x,_ in pairs),
                soft_fail_fraction1=fractions[0], soft_fail_fraction2=fractions[1])


def save(path, rows):
    if rows:
        with Path(path).open("w",newline="") as output:
            writer = csv.DictWriter(output,delimiter="\t",lineterminator="\n",
                                    fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def calculate(q, samples, variant, passed):
    seed = (92000 if variant == "scan" else 91000) + PDG[q]
    print(f"Generating the {q} tagged pair using field {FIELD[q]} ({variant})", flush=True)
    folder = export(q, "" if variant == "stock" else variant+"_")
    settings(folder, seed, samples)
    if variant != "stock":
        stable_replay(folder)
    if variant in ("resolved","scan"):
        resolve_dead_cone(folder, 13 if variant == "resolved" else 12)
    if not integrate(folder):
        check(variant == "stock", f"Replay failed. Inspect {folder}")
        proc, = (folder/"SubProcesses").glob("P0_*")
        return failure(q, (proc/"check_poles.log").read_text(), (proc/"test_ME.log").read_text())
    record = audit(folder, seed, samples, variant, passed)
    print(record, flush=True)
    return record


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("madgraph", type=Path)
    p.add_argument("--work", type=Path, default=HERE.parents[1]/"results/native-top")
    p.add_argument("--channels", nargs="+", choices=list(MASS), default=list(MASS))
    p.add_argument("--points", type=int, default=262144)
    p.add_argument("--replay", action="store_true",
                   help="After stock failures, export separate precision replays and controls")
    args = p.parse_args()
    work, source = args.work.resolve(), args.madgraph.resolve()
    if "version = 3.8.1" not in (source/"VERSION").read_text().splitlines():
        p.error("Use MG5_aMC 3.8.1")
    if args.points < 200 or work.is_relative_to(source) or (work.exists() and any(work.iterdir())):
        p.error("Use an empty folder outside MG and at least 200 integration points")
    work.mkdir(parents=True,exist_ok=True)
    os.chdir(work)
    Path("home").mkdir()
    os.environ.update(HOME=str(work/"home"), MAKEFLAGS="-j1", OMP_NUM_THREADS="1",
                      OPENBLAS_NUM_THREADS="1")
    shutil.copytree(source, "MG", ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    with Path("MG/input/mg5_configuration.txt").open("a") as f:
        f.write("\nauto_update = 0\nnb_core = 1\nautomatic_html_opening = False\n")
    # Speed compilation of the unused IREGI backend only. MadLoop uses CutTools.
    mf = Path("MG/vendor/IREGI/src/makefile_ML5_lib")
    mf.write_text(mf.read_text().replace("\nFFLAGS=-O -g ", "\nFFLAGS=-O0 "))
    results, failures, controls = [], [], []
    for q in dict.fromkeys(args.channels):
        record = calculate(q, args.points, "stock", 20)
        if "failed" in record:
            failures.append(record)
            save("stock-failures.tsv", failures)
            print(f"Unmodified MadFKS failed its pole check on {q}.", flush=True)
        else:
            results.append(record)
            save("native.tsv", results)
    if failures and not args.replay:
        raise SystemExit("One or more stock MadFKS comparisons failed. See stock-failures.tsv")
    if args.replay:
        for q in dict.fromkeys(args.channels):
            failed = next((x for x in failures if x["flavour"] == q), None)
            if not failed and q != "b":
                continue
            passed = failed["passed"] if failed else 20
            controls.append(calculate(q, args.points, "stable", passed))
            save("controls.tsv", controls)
            if failed:
                results.append(calculate(q, args.points, "resolved", passed))
                save("native.tsv", results)
            controls.append(calculate(q, args.points//2, "scan", passed))
            save("controls.tsv", controls)


if __name__ == "__main__":
    main()
