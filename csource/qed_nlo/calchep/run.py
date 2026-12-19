#!/usr/bin/env python3
"""Export and integrate massive QED matrix elements with CalcHEP VEGAS."""

import argparse
import csv
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
# Use distinct directory names on case-insensitive volumes.
PROCESSES = {
    "aaeE": "pair-production", "eEaa": "annihilation", "eaea": "compton",
    "eeee": "moller", "eEeE": "bhabha", "aaaa": "light-by-light",
}
TERMS = ("born", "two-body", "real-minus-subtraction")
FIELDS = ("process", "mass", "roots", "angle_cut", "profile", "inverse_alpha",
          "born_pb", "born_error_pb", "two_body_pb", "two_body_error_pb",
          "real_pb", "real_error_pb", "total_pb", "stat_error_pb")


def compile_host(args, legs):
    """Use the normal CalcHEP numerical hooks, with a signed NLO callback."""
    ch = args.calchep
    lib = ch / "lib"
    libs = ("n_calchep.o", "num_c.a", "sqme_aux.so", "lhapdf.so", "dynamic_me.a",
            "servNoX11.a", "serv.a", "libSLHAplus.a", "dummy.a", "ntools.a")
    output = args.output / f"host{legs}"
    command = [os.getenv("CXX", "c++"), "-std=c++17", "-O3", "-DNDEBUG",
               "-I", HERE, "-I", ROOT / "csource", "-I", ROOT / "source/internal/export", "-I", ch / "include",
               f'-DHEPCAT_CALCHEP_ROOT="{ch}"', f"-DHEPCAT_QED_LEGS={legs}",
               ROOT / "csource/external_templates/calchep-spinas.cpp",
               args.library, *(lib / name for name in libs),
               f"-Wl,-rpath,{lib}", f"-Wl,-rpath,{args.library.parent}",
               "-lm", "-lpthread", "-ldl", "-o", output]
    subprocess.run(command, check=True)
    return output


def beam_momentum(legs, roots, mass):
    """Equal and opposite beam momenta, including unequal Compton energies."""
    a, b = (0.0 if leg == "a" else mass for leg in legs[:2])
    return math.sqrt((roots**2 - (a+b)**2) * (roots**2 - (a-b)**2)) / (2*roots)


def set_once(pattern, replacement, text):
    result, count = re.subn(pattern, replacement, text, flags=re.MULTILINE)
    if count != 1:
        raise ValueError(f"Unexpected CalcHEP session format for {pattern!r}")
    return result


def calls(args, mode):
    if args.quick:
        return "1000x3 8000x4"
    if mode == 2:
        return "100000x6 500000x8" if args.high_statistics else "25000x5 100000x6"
    return "100000x5 100000x5"


def calchep(folder, log_name, commands):
    path = folder / log_name
    with path.open("w") as log:
        proc = subprocess.run(["./n_calchep", "-blind", commands], cwd=folder,
                              stdout=log, stderr=subprocess.STDOUT)
    if proc.returncode:
        log_tail = path.read_text(errors="replace")[-1000:]
        raise RuntimeError(f"n_calchep exited {proc.returncode}. See {path}\n{log_tail}")


def prepare(args, folder, host, legs, mode, roots, cut):
    folder.mkdir(parents=True)
    for name in ("models", "tmp", "so_generated", "results"):
        (folder / "aux" / name).mkdir(parents=True)
    shutil.copy2(host, folder / "n_calchep")
    (folder / "channel.dat").write_text(
        f"{legs} {mode} {args.mass} {roots} {args.inverse_alpha} {cut} {args.profile}\n"
        f"{args.models}\n")
    pcm = beam_momentum(legs, roots, args.mass)
    beams = f"inP1={pcm:.17g} inP2={pcm:.17g} inPD=0"
    (folder / "aux/session.dat").write_text(
        f'#Initial_state\n {beams}\n Polarizations= {{ 0 0 }}\n'
        ' StrFun1="OFF"\n StrFun2="OFF"\n#Parallelization   0\n#END\n')
    calchep(folder, "initialize.log", "[[[[[[[[[{0")
    session = folder / "session.dat"
    text = session.read_text()
    text = set_once("^#Vegas_calls .*", "#Vegas_calls " + calls(args, mode), text)
    if args.seed is not None:
        # CalcHEP uses a 48-bit state. Match the Born and two-body
        # streams, and separate radiation and different reactions.
        stream = 2 * list(PROCESSES).index(legs) + int(mode == 2)
        state = ((args.seed + stream) % 2**32 << 16) | 0x330E
        text = set_once("^#Random .*", f"#Random {state:012X}", text)
    # CalcHEP writes its default beam settings with only six decimals.
    text = set_once("^#Initial_state .*", "#Initial_state  " + beams, text)
    if mode == 2:
        # Leg five is the unresolved photon in the HEPCAT sector map.
        text = set_once("^12 -> 3 , 45", "12 -> 5 , 34", text)
        text = set_once("^45 -> 4 , 5", "34 -> 3 , 4", text)
    session.write_text(text)


def integrate(folder, uniform=False):
    # CalcHEP 3.9.2's run_vegas command for an adapting grid followed by
    # a frozen grid. Launch directly so callback errors reach the log.
    start = time.monotonic()
    if uniform:
        # A sharp angular cut at |cos(theta)| = 0.8 falls exactly on
        # strata of the original two-body grid. Keep that alignment.
        session = folder / "session.dat"
        initial = next(row for row in session.read_text().splitlines()
                       if row.startswith("#Initial_state "))
        calchep(folder, "freeze.log", "[[[[[[[[[{[[[[[[{0")
        # The fixed-energy callback needs the original beam precision.
        session.write_text(set_once("^#Initial_state .*", initial, session.read_text()))
        calchep(folder, "vegas.log", "[[[[[[[[[{[[[{0")
    else:
        calchep(folder, "vegas.log", "[[[[[[[[[{[[[{[[{[{]]]{0")
    text = (folder / "session.dat").read_text()
    requested = int(re.search(r"^#Vegas_calls .*x(\d+)\s*$", text, re.M)[1])
    row = next(line for line in text.splitlines() if line.startswith("#Vegas_integral "))
    var, total, _, n, frozen, count, *_ = map(float, row.split()[1:])
    if (n != requested or frozen != 1 or count <= 0 or var < 0 or
            not math.isfinite(var) or not math.isfinite(total)):
        raise ValueError(f"Incomplete or invalid VEGAS results in {folder}")
    estimate, error = total/n, math.sqrt(var)/n
    print(f"  {folder.name:24} {estimate:.11g} +/- {error:.4g} pb    "
          f"{count:.0f} evaluations, {time.monotonic()-start:.1f} s", flush=True)
    return estimate, error


def run(args, hosts, legs):
    light = legs == "aaaa"
    roots = args.roots or args.mass * (1.0 if light else 2.5)
    cut = args.angle_cut if "a" not in legs else 1.0
    print(f"{legs}  sqrt(s) = {roots:g} GeV, |cos(theta)| < {cut:g}", flush=True)
    if roots <= max(sum(legs[i] != "a" for i in pair) * args.mass
                    for pair in [(0, 1), (2, 3)]):
        raise ValueError(f"Energy at or below threshold for {legs}")
    results = [(0., 0.)] * len(TERMS)
    for mode in ([1] if light else [0, 1, 2]):
        folder = args.output / PROCESSES[legs] / TERMS[mode]
        prepare(args, folder, hosts[5 if mode == 2 else 4], legs, mode, roots, cut)
        if not args.prepare_only:
            results[mode] = integrate(folder, uniform=(cut == 0.8 and mode != 2))
    if args.prepare_only:
        return
    # Born is a separate diagnostic. The two-body term includes it.
    value = results[1][0] + results[2][0]
    error = math.hypot(results[1][1], results[2][1])
    print(f"  {'total':24} {value:.11g} +/- {error:.4g} pb\n", flush=True)
    return [legs, args.mass, roots, cut, args.profile, args.inverse_alpha,
            *(x for term in results for x in term), value, error]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--calchep", required=True, type=Path, help="CalcHEP 3.9.2 root")
    p.add_argument("--library", required=True, type=Path, help="HEPCAT QED NLO shared library")
    p.add_argument("--models", type=Path, default=ROOT / "models")
    p.add_argument("--output", required=True, type=Path, help="New directory for sessions and results")
    p.add_argument("--process", nargs="+", choices=PROCESSES, default=list(PROCESSES))
    p.add_argument("--mass", type=float, default=1.0)
    p.add_argument("--roots", type=float, help="Default is 2.5m, or m for four photons")
    p.add_argument("--inverse-alpha", type=float, default=137.035999084)
    p.add_argument("--angle-cut", type=float, default=0.8, help="Cosine acceptance for Moller and Bhabha")
    p.add_argument("--profile", type=float, default=0.5, help="Fraction of maximum photon energy")
    p.add_argument("--seed", type=int, help="Optional 32-bit seed for independent run checks")
    p.add_argument("--prepare-only", action="store_true", help="Build and initialize numerical sessions")
    size = p.add_mutually_exclusive_group()
    size.add_argument("--high-statistics", action="store_true")
    size.add_argument("--quick", action="store_true")
    args = p.parse_args()
    if not all(math.isfinite(x) and x > 0 for x in
               [args.mass, args.inverse_alpha, args.angle_cut, args.profile] +
               ([] if args.roots is None else [args.roots])):
        p.error("Expected positive finite parameters")
    if args.angle_cut >= 1 or args.profile >= 1:
        p.error("Expected angle cut below one and profile below one")
    if args.seed is not None and not 0 <= args.seed < 2**32:
        p.error("Expected a 32-bit unsigned seed")
    if len(set(args.process)) != len(args.process):
        p.error("Duplicate reactions")
    args.calchep = args.calchep.resolve(strict=True)
    args.library = args.library.resolve(strict=True)
    args.models = args.models.resolve(strict=True)
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    hosts = {4: compile_host(args, 4)}
    if any(legs != "aaaa" for legs in args.process):
        hosts[5] = compile_host(args, 5)
    if args.prepare_only:
        for legs in args.process:
            run(args, hosts, legs)
        return
    with (args.output / "results.tsv").open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for legs in args.process:
            writer.writerow(run(args, hosts, legs))
            f.flush()


if __name__ == "__main__":
    main()
