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

from fixed_beam import adapt_isr

HERE = Path(__file__).resolve().parent
# Keys, MG syntax, expected emitters (FKS merges identical legs).
CHANNELS = {
    "aaeE": ("a a > e- e+", (3, 4)),
    "eEaa": ("e- e+ > a a", (1, 2)),
    "eaea": ("e- a > e- a", (1, 3)),
    "eeee": ("e- e- > e- e-", (1, 2, 4)),
    "eEeE": ("e- e+ > e- e+", (1, 2, 3, 4)),
}
PILOT = (31029, 100, 2, 200, 2)
PRODUCTION = [(31030, 4096, 3, 262144, 6), (85117, 4096, 3, 500000, 6)]


def file_tag(channel):
    # eeee and eEeE collide on case-insensitive filesystems.
    return {"eeee": "moller", "eEeE": "bhabha"}.get(channel, channel)


def check_sectors(folder, channel):
    # The two-body recoil map assumes the extra photon is the last leg.
    proc, = (folder / "SubProcesses").glob("P0_*")
    info = (proc / "fks_info.inc").read_text()
    emitters = CHANNELS[channel][1]
    for index, expected in [("I", (5,) * len(emitters)), ("J", emitters)]:
        legs = re.search(r"DATA FKS_" + index + r"_D\s*/([^/]+)/", info)
        if not legs or tuple(map(int, legs[1].split(","))) != expected:
            raise ValueError(f"Unexpected FKS sectors in {proc}")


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


def prepare(folder, channel):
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
    run_card(folder, lpp1=0, lpp2=0, ebeam1=1.25, ebeam2=1.25, req_acc_fo=-1.,
             ptj=0., mll_sf=0., ptgmin=0., rphreco=0., r0gamma=0.,
             fixed_ren_scale=True, fixed_fac_scale=True, mur_ref_fixed=1.,
             muf_ref_fixed=1., reweight_scale=False, photons_from_lepton=False)
    if channel in ("eaea", "eEaa"):
        # No dressing. recmom counts multiple photons even at radius zero.
        run_card(folder, lepphreco=False, quarkphreco=False)
    with (cards / "run_card.dat").open("a") as file:
        file.write("\n True = fixed_qes_scale\n 1.0 = qes_ref_fixed\n")
    with (cards / "amcatnlo_configuration.txt").open("a") as file:
        file.write("\nnb_core = 1\nrun_mode = 0\nauto_update = 0\nautomatic_html_opening = False\n")
    replace_one(cards / "FKS_params.dat", "#NHelForMCoverHels\n4\n", "#NHelForMCoverHels\n-1\n")
    path = cards / "MadLoopParams.dat"
    path.write_text(re.sub(r"(?m)^#MLReductionLib\n.*$", "#MLReductionLib\n1", path.read_text()))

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
    if channel in ("eeee", "eEeE"):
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
    if channel != "aaeE":
        adapt_isr(folder)


def generate(channel):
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
set collier None
import model QEDmass-full
generate {reaction} QED^2=4 [QED]
output {folder}
quit
""")
    with Path(tag + ".export.log").open("w") as log:
        subprocess.run(["MG/bin/mg5_aMC", card], stdout=log, stderr=subprocess.STDOUT, check=True)
    if not (folder / "bin/calculate_xsect").is_file():
        raise RuntimeError(f"Incomplete MG export, see {tag}.export.log")
    check_sectors(folder, channel)
    prepare(folder, channel)
    return folder


def integrate(folder, channel, job):
    seed, ng, ig, np, it = job
    run_card(folder, iseed=seed, npoints_fo_grid=ng, niters_fo_grid=ig,
             npoints_fo=np, niters_fo=it)
    stem = f"{file_tag(channel)}-{seed}"
    log_path = Path(stem + ".log")
    events = folder / "Events"
    previous = set(events.glob("run_*"))
    with log_path.open("w") as log:
        subprocess.run(["bin/calculate_xsect", "NLO", "-f", "--nb_core=1"],
                       cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)
    if "Run complete" not in log_path.read_text():
        raise RuntimeError(f"Incomplete integration, see {log_path}")
    run, = set(events.glob("run_*")) - previous
    proc, = (folder / "SubProcesses").glob("P0_*")
    pole = (proc / "check_poles.log").read_text()
    soft = (proc / "test_ME.log").read_text()
    if not (re.search(r"PASSING THE CHECK\s+20\b", pole)
            and re.search(r"FAILING THE CHECK\s+0\b", pole)
            and len(re.findall(r"Sum of all orders:\s+Soft test\s+\d+ PASSED", soft)) == len(CHANNELS[channel][1])):
        raise RuntimeError(f"Check pole and soft tests in {proc}")
    Path(stem + ".checks").write_text(pole + "\n" + soft)
    # MadFKS prints the signed total AFTER the integral of the absolute weight.
    row = (run / "res_1.txt").read_text().strip().splitlines()[-1].split()
    value, error = float(row[0]), float(row[2])
    if not (math.isfinite(value) and math.isfinite(error) and error > 0):
        raise ValueError(f"Invalid result for {stem}")
    print(f"{stem}: {value:g} +/- {error:g} pb", flush=True)
    return value, error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mg", type=Path, help="installed MG5_aMC 3.8.1 directory")
    parser.add_argument("--work", type=Path, default=HERE.parents[1]/"results/qed-nlo-native")
    parser.add_argument("--channels", choices=CHANNELS, nargs="+", default=list(CHANNELS))
    parser.add_argument("--pilot-only", action="store_true")
    args = parser.parse_args()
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
            folder = generate(channel)
            out.writerow([channel, "pilot", *integrate(folder, channel, PILOT)])
            if not args.pilot_only:
                weights = []
                for job in PRODUCTION:
                    value, error = integrate(folder, channel, job)
                    out.writerow([channel, job[0], value, error])
                    weights.append((value, 1 / error**2))
                w = sum(weight for _, weight in weights)
                mean = sum(value * weight for value, weight in weights) / w
                out.writerow([channel, "combined", mean, 1 / math.sqrt(w)])
                print(f"{channel} combined: {mean:.6f} +/- {1 / math.sqrt(w):.6f} pb", flush=True)
            file.flush()


if __name__ == "__main__":
    main()
