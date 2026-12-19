#!/usr/bin/env python3
"""Native MadEvent surveys for QED with independent MadGraph and both HEPCAT models.

Run after exporting the projects in ../results/qed-mc/projects. Each job has an
isolated working directory. Use --collect to audit completed surveys in place.
Only a complete set of MadEvent symmetry-reduced channels enters summary.tsv.
For a native survey without exported projects, use --models native --mg /path/to/MG5
and run this script with a Python interpreter supported by that MG installation.
"""
import argparse
import csv
import filecmp
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1] / "results" / "qed-mc"
COLUMNS = "n k model pb err_pb rel_err seed trials channels path fortran_seed me_gev ee sde_strategy".split()
PDG = {11: "e-", -11: "e+", 22: "a"}
EXCLUDE = "b b~ c c~ d d~ g h mu+ mu- s s~ t ta+ ta- t~ u u~ ve ve~ vm vm~ vt vt~ w+ w- z"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def inputs(projects, n, k, model):
    project = projects / f"{n}-{k}-{4 if model == 'native' else model}"
    config = json.loads((project / "madevent-config.json").read_text())
    ids = config["PhysicalPDGs"]
    require(ids[:2] == [11, -11] and sorted(ids) == sorted([11, -11]*k + [22]*(n-2*k)),
            "unexpected physical external particles")
    require(config["AllowedParticlePDGs"] == [11, 22], "unexpected species")
    require(dict(zip(config["ParameterNames"], config["ParameterDefaults"])) ==
            {"Me": 0.0005, "EE": 0.31333}, "unexpected HEPCAT model parameters")
    return project, config


def settings(process, k, photons):
    card = (process / "Cards/run_card.dat").read_text()
    expected = dict(lpp1=0, lpp2=0, ebeam1=500, ebeam2=500, nhel=0)
    if k >= 2:
        expected.update(ptl=10, etal=2.5, drll=0.4, mmll=0)
        if photons:
            expected["dral"] = 0.4
    if photons:
        expected.update(pta=10, etaa=2.5)
        if photons >= 2:
            expected["draa"] = 0.4
    for field, value in expected.items():
        match = re.search(rf"(?m)^\s*(\S+)\s*=\s*{field}\b", card)
        require(match and float(match.group(1)) == value, f"run card mismatch {field}")
    param = (process / "Cards/param_card.dat").read_text()
    for field, index, value in (("Me", 11, .0005), ("aEWM1", 1, 4*math.pi/.31333**2)):
        match = re.search(rf"(?im)^\s*{index}\s+(\S+)\s*#\s*{field}\b", param)
        require(match and math.isclose(float(match.group(1)), value, rel_tol=1e-13),
                f"parameter card mismatch {field}")


def audit_grid(grid, n, seed):
    text = (grid / "log.txt").read_text()
    require("Explicitly summing over helicities" in text, "helicity sampling is active")
    require(re.search(rf"with seed\s+{seed}\b", text), "unexpected integration seed")
    def parameter(name):
        match = re.search(rf"(?im)^\s*{name}\s*=\s*(\S+)", text)
        require(match, f"missing runtime {name}")
        return float(match.group(1))

    me, ee = parameter("mdl_me"), parameter("mdl_ee")
    # MadEvent 3.8.1 writes aEWM1 via %e in Source/param_card.inc. Keep the
    # measured values and report the resulting shift without rescaling rates.
    require(math.isclose(me, .0005, rel_tol=1e-13) and
            math.isclose(ee, .31333, rel_tol=1e-8) and
            math.isclose(ee, math.sqrt(4*math.pi/parameter("aEWM1")), rel_tol=1e-13),
            "unexpected MadEvent runtime parameters")
    for cut, value in (("Et >", 10.0), ("Eta <", 2.5)):
        line = re.search(rf"(?m)^\s*{cut}(.+)", text)
        require(line and list(map(float, line[1].split())) == [value]*(n-2),
                f"missing or wrong {cut} in {grid}")
    rows = re.findall(r"(?m)^d R #.*?>(.*)", text)
    expected = [[0.]*(i+1) + [0.4]*(n-3-i) for i in range(n-3)]
    require([list(map(float, row.split())) for row in rows] == expected,
            f"wrong pair separation cuts in {grid}")
    return me, ee


def check_weights(process, n, compiled=False):
    manifest = json.loads((process / "hepcat-madevent.json").read_text())
    for part in manifest["Subprocesses"]:
        # Older exports have a flat partition and no PropagatorWeights field.
        if "PropagatorWeights" not in part or n == 4 or len(part["MapConfigurations"]) == 1:
            continue
        require(part["PropagatorWeights"] is True, "missing propagator weighting")
        matrix = (process / "SubProcesses" / part["Subprocess"] / "matrix.f").read_text()
        require("GET_CHANNEL_CUT(P,I)" in matrix, "missing MadEvent weight hook")
        card = (process / "Cards/run_card.dat").read_text()
        require(re.search(r"(?im)^\s*2\s*=\s*sde_strategy\b", card), "wrong sde_strategy")
        if compiled:
            require(strategy(process) == 2, "compiled strategy differs from run card")
    return manifest


def strategy(process):
    compiled = (process / "Source/run_card.inc").read_text()
    return int(re.search(r"(?im)^\s*SDE_STRAT\s*=\s*(\d+)", compiled).group(1))


def check_survey_steps(card, log, steps):
    """Verify the documented MadEvent survey completed on one active channel."""
    inputs = [line.split("!", 1)[0].split() for line in card.splitlines()]
    require(inputs[0] == ["5000", "5", "3"] and float(inputs[1][0]) == .01 and
            inputs[4] == ["0"], "unexpected survey grid or helicity sampling")
    iterations = re.findall(r"(?m)^\s*Iteration\s+(\d+)\s+Mean:", log)
    status = re.findall(r"(?m)^\s*Status\s+([\d.E+\-]+)\s+(\d+)\s+(\d+)", log)
    require(list(map(int, iterations)) == list(range(1, steps+1)) and
            len(status) == 1 and "Accumulated results:" in log, "incomplete iterations")
    accuracy, end, maximum = status[0]
    # MadEvent increases its iteration limit by two for multiple t channels.
    require(float(accuracy) == .01 and int(end) == steps+1 and int(maximum) in (5,7)
            and 3 <= steps <= int(maximum) and
            ("Finished due to accuracy" in log or steps == int(maximum)),
            "missing MadEvent stopping condition")


def audit(job, *, identity=None, export=None, standard=False):
    n, k, model = identity or job.name.split("-")
    n, k = int(n), int(k)
    log = (job / "survey.log").read_text()
    require("INFO: End survey" in log and "Cross-section" in log and "Traceback" not in log,
            "incomplete survey")
    seed = int(re.search(r"Using random number seed offset =\s*(\d+)", log).group(1))
    if export is None:
        process = job / "process" if model == "native" else next(job.glob("build/PROC_*"))
    else:
        process = export / "build" / ("PROC_" + export.name)
    if standard:
        require((process/"survey.cmd").read_text().splitlines() ==
                ["survey matched --accuracy=0.01 --points=5000 -f", "quit"],
                "nonstandard survey command")
    settings(process, k, n - 2*k)
    if model != "native":
        manifest = check_weights(process, n, compiled=True)
        require(manifest["Backend"] == "HEPCAT SPINAS" and
                Path(manifest["ExportDirectory"]).name == (job.name if export is None else export.name), "wrong export")
        require(not (process / "hepcat-native-error.json").exists(), "HEPCAT error")
    root = process / "SubProcesses"
    # iseed in run_card.dat resets to zero after use. Preserve both the requested
    # starting offset in survey.log and the actual seed used in the Fortran logs.
    fortran_seed = int((root / "randinit").read_text().split("=")[1])
    result = root / "results.dat"
    row = result.read_text().splitlines()[0].split()
    pb, error = map(float, row[:2])
    require(0 < pb < math.inf and 0 < error < math.inf, "invalid survey result")
    contributions, variances, trials = [], [], 0
    parameters = set()
    for symfile in root.glob("P*/symfact.dat"):
        if model == "native":
            matrix = (symfile.parent / "matrix1_optim.f").read_text()
            require("CALL FFV" in matrix and "HEPCAT" not in matrix.upper(),
                    "missing native MadGraph matrix")
        else:
            matrix = (symfile.parent / "matrix.f").read_text()
            require("hepcat_madevent_matrix" in matrix and "CALL FFV" not in matrix,
                    "missing HEPCAT matrix hook")
        for line in symfile.read_text().splitlines():
            channel, multiplicity = map(int, line.split())
            if multiplicity <= 0:
                continue
            # MadEvent's individual G*/results.dat already include the symmetry weights.
            channel_file = symfile.parent / f"G{channel}" / "results.dat"
            parameters.add(audit_grid(channel_file.parent, n, fortran_seed))
            part = channel_file.read_text().splitlines()[0].split()
            if standard:
                check_survey_steps((channel_file.parent/"input_app.txt").read_text(),
                                   (channel_file.parent/"log.txt").read_text(), int(part[5]))
                trials += int(part[3])
            value, sigma = map(float, part[:2])
            require(value > 0 and sigma > 0, f"empty or invalid channel G{channel}")
            contributions.append(value)
            variances.append(sigma*sigma)
    require(math.isclose(sum(contributions), pb, rel_tol=2e-4) and
            math.isclose(math.sqrt(sum(variances)), error, rel_tol=2e-4),
            "channel totals disagree with the survey")
    if standard:
        require(trials == int(row[3]), "unexpected total number of integration trials")
    require(len(parameters) == 1, "runtime parameters differ across channels")
    return (n, k, model, pb, error, error / pb, seed, int(row[3]),
            len(contributions), result.relative_to(job.parent), fortran_seed, *parameters.pop(), strategy(process))


def collect(directory):
    rows, problems = [], []
    for job in sorted(directory.glob("[4-9]-[1-4]-*")):
        if not (job / "survey.log").exists():
            continue
        try:
            rows.append(audit(job))
        except (OSError, StopIteration, ValueError, AttributeError, IndexError) as exc:
            problems.append(f"{job.name}: {exc}")
    table = directory / "summary.tsv"
    with tempfile.NamedTemporaryFile(mode="w", dir=directory, delete=False) as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(rows)
    Path(out.name).replace(table)
    (directory / "incomplete.txt").write_text("".join(p+"\n" for p in problems))
    print(f"{len(rows)} completed surveys", *problems, sep="\n", flush=True)
    return problems


def run(job, command, log, cwd=None, mode="w"):
    start = time.monotonic()
    with (job / log).open(mode) as stream:
        subprocess.run(command, cwd=cwd or job, stdout=stream, stderr=subprocess.STDOUT,
                       check=True, env={**os.environ, "MAKEFLAGS": "-j1",
                                        "PYTHONDONTWRITEBYTECODE": "1"})
    with (job / "commands.jsonl").open("a") as trace:
        trace.write(json.dumps({"argv": list(map(str, command)), "cwd": str(cwd or job),
                                "log": log, "wall_seconds": time.monotonic() - start}) + "\n")


def native(job, config, n):
    mg = Path(config["MadGraphDirectory"])
    # Do not import a HEPCAT-calculated matrix element for the reference.
    shutil.copytree(mg / "models/sm", job / "reference-model", ignore=shutil.ignore_patterns("*.pkl", "__pycache__"))
    final = " ".join(PDG[x] for x in config["PhysicalPDGs"][2:])
    compiler = shutil.which("gfortran")
    require(compiler, "gfortran required")
    order = 4 if n == 4 else 8
    commands = job / "generate.mg5"
    commands.write_text(f"""set auto_update 0 --no_save
set automatic_html_opening False --no_save
set notification_center False --no_save
set fortran_compiler {compiler} --no_save
import model ./reference-model-full
generate e- e+ > {final} / {EXCLUDE} QCD<={order} QED<={order}
output madevent process -f -nojpeg
quit
""")
    run(job, [config["PythonExecutable"], mg / "bin/mg5_aMC", "-s", commands], "generate.log")
    process = job / "process"
    param = process / "Cards/param_card.dat"
    text = param.read_text()
    for index, field, value in [(11, "Me", 0.0005), (11, "yme", 0.0005),
                                (1, "aEWM1", 4*math.pi/.31333**2)]:
        text, hits = re.subn(rf"(?im)^ +{index} +\S+(?= +# *{field}\b)", f"  {index} {value}", text)
        require(hits == 1, f"missing or duplicate {field} in SM parameter card")
    param.write_text(text)
    with (process / "Cards/me5_configuration.txt").open("a") as out:
        out.write("\nrun_mode = 0\nnb_core = 1\nautomatic_html_opening = False\nnotification_center = False\n")
    return process


def survey(args, tag, model):
    n, k = map(int, tag.split("-"))
    require(4 <= n <= 9 and 1 <= k <= n//2, "invalid QED family")
    if model == "native" and args.mg:
        # Match the ordering from export.cpp after crossing all final legs.
        final_pair = [11, -11] if k == 2 else [-11, 11]
        config = {"MadGraphDirectory": str(args.mg.resolve()), "PythonExecutable": sys.executable,
                  "PhysicalPDGs": [11, -11] + final_pair*(k-1) + [22]*(n-2*k)}
    else:
        project, config = inputs(args.projects.resolve(), n, k, model)
        require((project / "READY").exists(), "export not complete")
    job = args.output / f"{n}-{k}-{model}"
    job.mkdir(parents=True, exist_ok=False)
    print(job.name, "started", flush=True)
    if model == "native":
        process = native(job, config, n)
    else:
        build = job / "build"
        flags = ["-DCMAKE_BUILD_TYPE=Release"]
        if args.optimization:
            flags.append(f"-DCMAKE_CXX_FLAGS_RELEASE=-O{args.optimization} -DNDEBUG")
        run(job, ["cmake", "-S", project, "-B", build, *flags], "build.log")
        name = config["ProcessName"]
        if args.reuse_ch:
            # Share only the immutable SPINAS archive. Build the actual MadEvent
            # bridge and its process in a fresh, independent build directory.
            ch = ROOT / "ch" / job.name
            core = ch / f"lib{name}_process.a"
            cache = (ch / "CMakeCache.txt").read_text().splitlines()
            original = ROOT / "projects" / job.name
            require(f"CMAKE_HOME_DIRECTORY:INTERNAL={original}" in cache and
                    "CMAKE_BUILD_TYPE:STRING=Release" in cache, "wrong CalcHEP build tree")
            for source in [original / "process.cpp", *original.glob("*.hpp")]:
                require(source.stat().st_mtime_ns <= core.stat().st_mtime_ns, "stale process archive")
                require(filecmp.cmp(source, project / source.name, shallow=False),
                        "SPINAS source differs from the shared build")
            shutil.copy2(core, build / core.name)
            run(job, ["cmake", "--build", build, "--target", name+"_madevent_matrix/fast",
                      "--parallel", "1"], "build.log", mode="a")
            run(job, [config["PythonExecutable"], project / "madevent-runtime.py",
                      "--configuration", project / "madevent-config.json",
                      "--bridge-link-file", build / "madevent-link.json", "--prepare",
                      "--refresh-generated"], "build.log", cwd=build, mode="a")
        else:
            run(job, ["cmake", "--build", build, "--target", name+"_madevent_process",
                      "--parallel", "1"], "build.log", mode="a")
        process = build / config["SessionDirectory"]
        check_weights(process, n)
    settings(process, k, n-2*k)
    seed = args.seed_offset + 10000*n + 1000*k + (123 if model == "native" else 120+int(model))
    card = process / "Cards/run_card.dat"
    data, hits = re.subn(r"(?m)^ +0\s*=\s*iseed\b", f"  {seed} = iseed", card.read_text())
    require(hits == 1, "expected one seed entry")
    card.write_text(data)
    acc, points, iterations = {4:(.003,5000,6), 5:(.008,2500,5), 6:(.018,800,4)}.get(n,(.03,800,4))
    command = (f"survey matched --accuracy={args.accuracy or acc} --points={args.points or points} "
               f"--iterations={args.iterations or iterations} -f\nquit\n")
    (process / "survey.cmd").write_text(command)
    run(job, [config["PythonExecutable"], "bin/madevent", "survey.cmd"], "survey.log", process)
    record = audit(job)
    require(seed == record[6], "MadEvent did not consume expected seed")
    print(job.name, record[3], "+-", record[4], "pb", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("families", nargs="*", help="N-K, for example 4-1 4-2")
    parser.add_argument("--output", type=Path, default=ROOT / "mg")
    parser.add_argument("--projects", type=Path, default=ROOT / "projects")
    parser.add_argument("--mg", type=Path, help="MadGraph root for a standalone native run")
    parser.add_argument("--collect", action="store_true", help="only audit existing surveys")
    parser.add_argument("--models", nargs="+", choices=["native", "4", "5"], default=["native", "4", "5"])
    parser.add_argument("--optimization", choices=list("0123s"), help="override the C++ compiler optimization level")
    parser.add_argument("--reuse-ch", action="store_true", help="reuse matching Release SPINAS archive, Unix Makefiles only")
    parser.add_argument("--accuracy", type=float)
    parser.add_argument("--points", type=int)
    parser.add_argument("--iterations", type=int)
    parser.add_argument("--seed-offset", type=int, default=0)
    args = parser.parse_args()
    args.output = args.output.resolve()
    if args.mg and args.models != ["native"]:
        parser.error("--mg requires --models native")
    if args.reuse_ch and args.optimization:
        parser.error("--reuse-ch takes the optimization level of the existing archive")
    if args.collect:
        if args.families:
            parser.error("omit families when collecting")
        if collect(args.output):
            raise SystemExit(1)
    elif args.families:
        for tag in args.families:
            for model in args.models:
                try:
                    survey(args, tag, model)
                finally:
                    collect(args.output)
    else:
        parser.error("specify families or --collect")


if __name__ == "__main__":
    main()
