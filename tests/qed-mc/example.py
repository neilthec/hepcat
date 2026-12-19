#!/usr/bin/env python3
"""Run the documented eeAAA integrations with fresh native and HEPCAT amplitudes.

Use the same Python as MadGraph, e.g. python3.11 tests/qed-mc/example.py.
First build tests/results/qed-mc/export. A fresh --output directory is required.
For other processes use --family 6-2 --models native 4 5, for example.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys

import calchep
import madgraph as mg


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_ch(out, job, model, project, cfg, library):
    name = cfg["ProcessName"]
    exported = calchep.generated_order(project)
    ch = calchep.ROOT.parent / "CalcHEP/calchep_3.9.2"
    os.environ["CALCHEP"] = str(ch)
    if model == "native":
        exe, order = calchep.native_build(ch, out / "ch" / job.name, list(exported), library)
        work = exe.parent
        (work / "aux").mkdir(exist_ok=True)
        generated = (project / "calchep-session-defaults.dat").read_text()
        # Native CalcHEP sorts the final legs. Translate only the decay coordinates.
        (work / "aux/session.dat").write_text(calchep.native_card(generated, order))
    else:
        build = job / "build"
        mg.run(job, ["cmake", "--build", build, "--target", "n_calchep", "--parallel", "1"],
               "build.log", mode="a")
        work = build / "results"
        order = exported
    card = work / "aux/session.dat"
    text = card.read_text()
    if model != "native":
        mg.require(text == (project/"calchep-session-defaults.dat").read_text(),
                   "CalcHEP is not using the exported session")
    mg.require(order[:2] == "eE" and sorted(order[2:]) == sorted(exported[2:]) and ("#Vegas_calls " + calchep.expected_grid(order)) in text
               and "#Random" not in text and "#Parallelization" not in text, "unexpected defaults")
    calchep.verify_cuts(text, order, require_aliases=True)
    # Read and record generated inputs without editing any session or run card.
    (work / "default-session.dat").write_text(text)
    mg.run(job, [ch / "bin/run_vegas"], "vegas.log", work)
    result = calchep.report(work, order, model, "default", True, name)
    result["log"] = str(Path(result["log"]).relative_to(out))
    result["err_pb"] = result.pop("error_pb")
    result["sha256_binary"] = digest(work / "n_calchep")
    if model == "native" and library:
        result.update(native_library=str(library), sha256_library=digest(library))
    return result


def run_mg(job, model, n, k, cfg):
    name = cfg["ProcessName"]
    build = job / "build"
    if model == "native":
        process = mg.native(job, cfg, n)
    else:
        mg.run(job, ["cmake", "--build", build, "--target", name + "_madevent_process", "--parallel", "1"],
               "build.log", mode="a")
        process = build / cfg["SessionDirectory"]
    mg.settings(process, k, n - 2*k)
    for filename in ("run_card.dat", "param_card.dat", "me5_configuration.txt"):
        shutil.copyfile(process / "Cards" / filename, job / filename)
    (process / "survey.cmd").write_text("survey matched --accuracy=0.01 --points=5000 -f\nquit\n")
    mg.run(job, [sys.executable, "bin/madevent", "survey.cmd"], "survey.log", process)
    survey = dict(zip(mg.COLUMNS, mg.audit(job, standard=True)))
    survey["path"] = str(Path("mg") / survey["path"])
    return survey


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=mg.ROOT / "example")
    parser.add_argument("--family", default="5-1", help="Number of legs and charged pairs, e.g. 6-2")
    parser.add_argument("--models", nargs="+", choices=["native", "4", "5"], default=["native", "4", "5"])
    parser.add_argument("--engines", nargs="+", choices=["calchep", "madevent"],
                        default=["calchep", "madevent"], help="Run one or both integrations")
    parser.add_argument("--native-library", type=Path, help="Existing independent CalcHEP library")
    args = parser.parse_args()
    library = args.native_library.resolve() if args.native_library else None
    n, k = map(int, args.family.split("-"))
    if not (4 <= n <= 9 and 1 <= k <= n//2) or len(set(args.models)) != len(args.models):
        parser.error("Expected a four- to nine-leg family and distinct models")
    if len(set(args.engines)) != len(args.engines):
        parser.error("Duplicate integration engine")
    out = args.output.resolve()
    out.mkdir(parents=True)
    os.environ.update(MAKEFLAGS="-j1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    adapters = calchep.ROOT / "source/internal/export"
    hashes = {name: digest(adapters / name)
              for name in ("calchep-spinas-runtime.hpp", "madevent-runtime.py")}
    for model in sorted({"4" if m == "native" else m for m in args.models}):
        project = out / "projects" / f"{n}-{k}-{model}"
        mg.run(out, [mg.ROOT / "export", str(n), str(k), model, project, sys.executable],
               "export.log", calchep.ROOT, mode="a")
        for name, expected in hashes.items():
            mg.require(digest(project / name) == expected, "stale adapter " + name)
    (out / "adapters.json").write_text(json.dumps(hashes, indent=2) + "\n")
    records = {}
    failed = False
    for model in args.models:
        job = out / "mg" / f"{n}-{k}-{model}"
        job.mkdir(parents=True)
        records[model] = {}
        for engine in args.engines:
            print(job.name, engine, flush=True)
            try:
                project, cfg = mg.inputs(out / "projects", n, k, model)
                build = job / "build"
                if model != "native" and not (build / "Makefile").is_file():
                    mg.run(job, ["cmake", "-S", project, "-B", build, "-DCMAKE_BUILD_TYPE=Release"], "build.log")
                result = (run_ch(out, job, model, project, cfg, library) if engine == "calchep"
                          else run_mg(job, model, n, k, cfg))
                if model != "native":
                    name = "calchep-spinas-runtime.hpp" if engine == "calchep" else "madevent-runtime.py"
                    mg.require(digest(adapters / name) == hashes[name], "adapter changed during integration: " + name)
                print(job.name, engine, "pb", result["pb"], result["err_pb"], flush=True)
            except Exception as exc:
                result = {"error": str(exc)}
                failed = True
                print(job.name, engine, "FAILED", exc, flush=True)
            records[model][engine] = result
            calchep.save_json(out / "summary.json", records)
    if failed:
        raise SystemExit("One or more integrations failed. See summary.json.")


if __name__ == "__main__":
    main()
