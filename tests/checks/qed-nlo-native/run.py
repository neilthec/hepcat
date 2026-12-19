#!/usr/bin/env python3
"""Generate and integrate fixed-energy e±/photon QED with MadLoop and MadFKS."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from types import SimpleNamespace

from fixed_beam import adapt_isr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "csource/qed_nlo"))
from channels import FIVE, SIX, code, kinematics

# Keys, MG syntax, expected emitters (FKS merges identical legs).
CHANNELS = {
    "aaeE": ("a a > e- e+", (3, 4)),
    "eEaa": ("e- e+ > a a", (1, 2)),
    "eaea": ("e- a > e- a", (1, 3)),
    "eeee": ("e- e- > e- e-", (1, 2, 4)),
    "eEeE": ("e- e+ > e- e+", (1, 2, 3, 4)),
}
FOUR = tuple(CHANNELS)
names = {"a": "a", "e": "e-", "E": "e+"}
for legs in FIVE + SIX:
    if not legs.strip("a"):
        continue  # Loop-induced, no ordinary NLO Born process.
    reaction = " ".join(names[c] for c in legs[:2]) + " > " + " ".join(names[c] for c in legs[2:])
    CHANNELS[legs] = (reaction, None)

PILOT = (31029, 100, 2, 200, 2)
PRODUCTION = {
    4: [(31030, 4096, 3, 262144, 6), (85117, 4096, 3, 500000, 6)],
    5: [(49053, 4096, 3, 32768, 5)],
    6: [(49054, 2048, 3, 8192, 5)],
}


def file_tag(channel):
    if len(channel) > 4:
        return code(channel)
    # eeee and eEeE collide on case-insensitive filesystems.
    return {"eeee": "moller", "eEeE": "bhabha"}.get(channel, channel)


def check_sectors(folder, channel):
    # The recoil map assumes the extra photon is the last leg.
    proc, = (folder / "SubProcesses").glob("P0_*")
    info = (proc / "fks_info.inc").read_text()
    emitters = CHANNELS[channel][1]
    if emitters is None:
        def indices(index):
            data = re.search(r"DATA FKS_" + index + r"_D\s*/([^/]+)/", info)
            if data is None:
                raise ValueError(f"Missing FKS_{index}_D in {proc}")
            return tuple(map(int, data[1].replace("\n", "").replace("$", "").split(",")))
        emitted, emitters = indices("I"), indices("J")
        if not emitters or emitted != (len(channel) + 1,) * len(emitters):
            raise ValueError(f"Unexpected radiated legs {emitted} in {proc}")
        if any(i < 1 or i > len(channel) or channel[i - 1] == "a" for i in emitters):
            raise ValueError(f"Unexpected charged emitters {emitters} in {proc}")
        return len(emitters)
    for index, expected in [("I", (5,) * len(emitters)), ("J", emitters)]:
        legs = re.search(r"DATA FKS_" + index + r"_D\s*/([^/]+)/", info)
        if not legs or tuple(map(int, legs[1].split(","))) != expected:
            raise ValueError(f"Unexpected FKS sectors in {proc}")
    return len(emitters)


def replace_one(path, before, after):
    text = path.read_text()
    if text.count(before) != 1:
        raise ValueError(f"Expected one {before!r} in {path}")
    path.write_text(text.replace(before, after))


def run_card(folder, **settings):
    path = folder / "Cards/run_card.dat"
    text = path.read_text()
    for key, value in settings.items():
        text, n = re.subn(r"(?im)^[ \t]*[^!#=\n]+(=[ \t]*" + key + r"\b)",
                          lambda m: f" {value} " + m[1], text)
        if n != 1:
            raise ValueError(f"Cannot set {key} in {path}")
    path.write_text(text)


def prepare(folder, channel, virtual_fraction, isotropic_born, collier, single_grid):
    # Fix an invalid counterterm identifier and preserve the input precision.
    for path in folder.rglob("*"):
        if path.is_symlink() or path.suffix not in {".inc", ".f", ".f90"}:
            continue
        data = path.read_bytes()
        if b"-_0" in data:
            path.write_bytes(data.replace(b"-_0", b"m_0"))
    for path in [Path("MG/models/check_param_card.py"), folder / "bin/internal/check_param_card.py"]:
        text = path.read_text()
        path.write_text(text.replace("('%e'%float(value))", "('%.16e'%float(value))"))
    # No charged massless species. The unused quark fields in loop_sm
    # would otherwise give a nonzero light-flavour count.
    replace_one(folder / "Source/MODEL/coupl.inc", "PARAMETER(NF=3D0)", "PARAMETER(NF=0D0)")
    cards = folder / "Cards"
    params = cards / "param_card.dat"
    text = params.read_text()
    for key, value in [("Me", "1.0"), ("yme", "1.0"), ("aEWM1", "137.035999084")]:
        text, n = re.subn(r"(?m)^(\s*\d+\s+)\S+(\s+# " + key + r"\s*$)",
                          lambda m: m[1] + value + m[2], text)
        if n != 1:
            raise ValueError(f"Cannot set {key} in {params}")
    params.write_text(text)
    energy, cut = kinematics(SimpleNamespace(mass=1., roots=None), channel)
    run_card(folder, lpp1=0, lpp2=0, ebeam1=energy/2, ebeam2=energy/2, req_acc_fo=-1.,
             ptj=0., mll_sf=0., ptgmin=0., rphreco=0., r0gamma=0.,
             fixed_ren_scale=True, fixed_fac_scale=True, mur_ref_fixed=1.,
             muf_ref_fixed=1., reweight_scale=False, photons_from_lepton=False)
    if "a" in channel[2:]:
        # No dressing. recmom counts multiple photons even at radius zero.
        run_card(folder, lepphreco=False, quarkphreco=False)
    with (cards / "run_card.dat").open("a") as file:
        file.write("\n True = fixed_qes_scale\n 1.0 = qes_ref_fixed\n")
    with (cards / "amcatnlo_configuration.txt").open("a") as file:
        file.write("\nnb_core = 1\nrun_mode = 0\nauto_update = 0\nautomatic_html_opening = False\n")
    replace_one(cards / "FKS_params.dat", "#NHelForMCoverHels\n4\n", "#NHelForMCoverHels\n-1\n")
    if virtual_fraction != 1:
        replace_one(cards / "FKS_params.dat", "#VirtualFraction\n1.0d0\n",
                    f"#VirtualFraction\n{virtual_fraction}\n")
    path = cards / "MadLoopParams.dat"
    reduction = "7|1" if collier else "1"
    path.write_text(re.sub(r"(?m)^#MLReductionLib\n.*$", "#MLReductionLib\n"+reduction, path.read_text()))

    # The standalone pole check must use the same incoming masses and scale.
    src = folder / "SubProcesses"
    pole = src / "check_poles.f"
    replace_one(pole, "ren_scale = energy/2.0d0", "ren_scale = 1d0")
    text = pole.read_text()
    start = text.index("                  p_born(0,1) = energy/2d0")
    end = text.index("              endif", start)
    pole.write_text(text[:start] + """                  call mom2cx(energy,pmass(1),pmass(2),1d0,
     $                   0d0,p_born(0,1),p_born(0,2))
""" + text[end:])
    photons = channel[2:].count("a") if len(channel) > 4 else 0
    if photons:
        threshold = .1*(energy-(len(channel)-2-photons))
        marker = "      passcuts_user=.true. ! event is okay; otherwise it is changed"
        replace_one(src / "cuts.f", marker, marker + f"""
      if(count(istatus.eq.1.and.ipdg.eq.22.and.
     $    p(0,:).ge.{threshold:.16f}d0).lt.{photons}) then
         passcuts_user=.false.
         return
      endif""")
    if cut < 1:
        marker = "      passcuts_user=.true. ! event is okay; otherwise it is changed"
        replace_one(src / "cuts.f", marker, marker + """
      do i=1,nexternal
         if (istatus(i).eq.1.and.abs(ipdg(i)).eq.11.and.
     $       p(0,i).gt.0d0) then
            if (p(3,i)**2.ge.0.64d0*sum(p(1:3,i)**2)) then
               passcuts_user=.false.
               return
            endif
         endif
      enddo""")
    if channel[:2] != "aa" or isotropic_born:
        adapt_isr(folder, isotropic_born)
    if single_grid:
        # All Born charts now have identical full support. Replace the
        # partition of unity by a single unit weight. The .0 suffix tells
        # MadFKS to include every incoming and outgoing radiator.
        replace_one(src / "symmetry_fks_v3.f",
                    "      open(unit=26,file='channels.txt',status='unknown')",
                    "      two_jobs=.false.\n"
                    "      open(unit=26,file='channels.txt',status='unknown')")
        replace_one(src / "symmetry_fks_v3.f", "               goto 100\n            endif\n         endif\n      enddo\n      close(26)",
                    "               goto 100\n            endif\n            exit\n         endif\n      enddo\n      close(26)")
        for name, spaces in [("enhance",12),("enhance_real",15)]:
            replace_one(src / "fks_singular.f",
                        f"{name}=amp2(mapconfig(this_config,0))/xtot\n"
                        + " "*spaces + f"{name}={name}*diagramsymmetryfactor",
                        f"{name}=1d0")


def generate(channel, virtual_fraction, isotropic_born, collier, single_grid):
    tag = file_tag(channel)
    folder = Path("NLO_" + tag)
    reaction, _ = CHANNELS[channel]
    print(f"Exporting {reaction}", flush=True)
    card = Path(tag + ".mg5")
    card.write_text(f"""set automatic_html_opening False
set auto_update 0
set nb_core 1
set output_dependencies external
set ninja None
set collier {collier or "None"}
import model QEDmass-full
generate {reaction} QED^2={2*(len(channel)-2)} [QED]
output {folder}
quit
""")
    with Path(tag + ".export.log").open("w") as log:
        subprocess.run(["MG/bin/mg5_aMC", card], stdout=log, stderr=subprocess.STDOUT, check=True)
    if not (folder / "bin/calculate_xsect").is_file():
        raise RuntimeError(f"Incomplete MG export, see {tag}.export.log")
    if collier and "-lcollier" not in (folder / "Source/make_opts").read_text():
        raise RuntimeError(f"MadGraph did not link COLLIER, see {tag}.export.log")
    check_sectors(folder, channel)
    prepare(folder, channel, virtual_fraction, isotropic_born, collier, single_grid)
    return folder


def integrate(folder, channel, job):
    seed, ng, ig, np, it = job
    run_card(folder, iseed=seed, npoints_fo_grid=ng, niters_fo_grid=ig,
             npoints_fo=np, niters_fo=it)
    stem = f"{file_tag(channel)}-{seed}"
    log_path = Path(stem + ".log")
    events = folder / "Events"
    previous = set(events.glob("run_*"))
    started=time.monotonic()
    with log_path.open("w") as log:
        subprocess.run(["bin/calculate_xsect", "NLO", "-f", "--nb_core=1"],
                       cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)
    elapsed = time.monotonic()-started
    if "Run complete" not in log_path.read_text():
        raise RuntimeError(f"Incomplete integration, see {log_path}")
    run, = set(events.glob("run_*")) - previous
    proc, = (folder / "SubProcesses").glob("P0_*")
    pole = (proc / "check_poles.log").read_text()
    if "#MLReductionLib\n7|1" in (folder / "Cards/MadLoopParams.dat").read_text():
        if not re.search(r"MLReductionLib\s*=\s*7\|1", pole) or "Complex One-Loop Library" not in pole:
            raise RuntimeError(f"MadLoop did not initialize COLLIER in {proc}")
    soft = (proc / "test_ME.log").read_text()
    if not (re.search(r"PASSING THE CHECK\s+20\b", pole)
            and re.search(r"FAILING THE CHECK\s+0\b", pole)
            and len(re.findall(r"Sum of all orders:\s+Soft test\s+\d+ PASSED", soft)) == check_sectors(folder, channel)):
        raise RuntimeError(f"Check pole and soft tests in {proc}")
    Path(stem + ".checks").write_text(pole + "\n" + soft)
    # MadFKS prints the signed total AFTER the integral of the absolute weight.
    row = (run / "res_1.txt").read_text().strip().splitlines()[-1].split()
    value, error = float(row[0]), float(row[2])
    if not (math.isfinite(value) and math.isfinite(error) and error > 0):
        raise ValueError(f"Invalid result for {stem}")
    print(f"{stem}: {value:g} +/- {error:g} pb", flush=True)
    with Path("launch_times.csv").open("a", newline="") as output:
        table = csv.writer(output)
        if output.tell() == 0:
            table.writerow(["channel", "seed", "grid", "grid_iters", "points", "iters", "launch_wall_s"])
        table.writerow([channel, *job, elapsed])
    return value, error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mg", type=Path, help="installed MG5_aMC 3.8.1 directory")
    parser.add_argument("--work", type=Path, default=HERE.parents[1]/"results/qed-nlo-native")
    parser.add_argument("--channels", choices=CHANNELS, nargs="+", default=list(FOUR))
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--pilot-only", action="store_true")
    selection.add_argument("--sample", nargs=5, type=int, action="append",
                           metavar=("SEED","GRID","GRID_ITERS","POINTS","ITERS"),
                           help="Replace defaults by one or more independently seeded samples.")
    parser.add_argument("--virtual-fraction", type=float,
                        help="Initial MadFKS virtual fraction, then MINT adapts it.")
    parser.add_argument("--isotropic-born", action="store_true",
                        help="Use common recursive decay coordinates for all Born channels.")
    parser.add_argument("--collier", type=Path, help="MadLoop COLLIER library directory. "
                        "Use COLLIER first and CutTools for rescue. Default is CutTools only.")
    parser.add_argument("--single-grid", action="store_true",
                        help="Use a single isotropic Born grid while retaining all FKS sectors.")
    args = parser.parse_args()
    if args.collier:
        args.collier = args.collier.resolve(strict=True)
        if not ((args.collier / "libcollier.a").is_file() and (args.collier / "modules").is_dir()):
            parser.error("--collier must contain libcollier.a and modules/")
        if any(c.isspace() for c in str(args.collier)):
            parser.error("MadGraph requires a library path without whitespace")
        for env in ("LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH"):
            os.environ[env] = os.pathsep.join(filter(None, [str(args.collier), os.environ.get(env)]))

    if args.virtual_fraction is not None and not .005 <= args.virtual_fraction <= 1.:
        parser.error("Initial virtual fraction must lie between 0.005 and 1.")
    if args.sample:
        if any(min(job) < 1 for job in args.sample) or len({job[0] for job in args.sample}) != len(args.sample):
            parser.error("Use positive sample parameters and distinct seeds.")
    mg = args.mg.resolve(strict=True)
    work = args.work.resolve()
    if work.is_relative_to(mg) or (work.exists() and any(work.iterdir())):
        parser.error("Use an empty work directory outside the MG installation")
    work.mkdir(parents=True, exist_ok=True)
    os.chdir(work)
    os.environ.update(HOME=str(work / "home"), MAKEFLAGS="-j1", OPENBLAS_NUM_THREADS="1",
                      OMP_NUM_THREADS="1")
    Path("home").mkdir()
    subprocess.run([sys.executable, HERE / "bootstrap.py", mg], check=True)
    with Path("cross_sections.csv").open("w", newline="") as file:
        out = csv.writer(file)
        out.writerow(["channel", "sample", "total_pb", "mc_error_pb"])
        for channel in dict.fromkeys(args.channels):
            fraction = args.virtual_fraction
            if fraction is None:
                fraction = .01 if len(channel) == 6 else 1.
            folder = generate(channel, fraction, args.isotropic_born or args.single_grid,
                              args.collier, args.single_grid)
            if args.pilot_only or (len(channel) == 4 and not args.sample):
                out.writerow([channel, "pilot", *integrate(folder, channel, PILOT)])
                file.flush()
            if not args.pilot_only:
                weights = []
                for job in args.sample or PRODUCTION[len(channel)]:
                    value, error = integrate(folder, channel, job)
                    out.writerow([channel, job[0], value, error])
                    file.flush()
                    weights.append((value, 1 / error**2))
                w = sum(weight for _, weight in weights)
                mean = sum(value * weight for value, weight in weights) / w
                out.writerow([channel, "combined", mean, 1 / math.sqrt(w)])
                print(f"{channel} combined: {mean:.9g} +/- {1 / math.sqrt(w):.6g} pb", flush=True)
            file.flush()


if __name__ == "__main__":
    main()
