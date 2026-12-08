#!/usr/bin/env python3
"""Generate, time and validate the actual per-helicity amplitudes of a QED model."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import platform
import subprocess
import sys
from pathlib import Path
from statistics import median

SOURCE = Path(__file__).resolve().parent
REPOSITORY = SOURCE.parent.parent
ALL_FAMILIES = [(n, k) for n in range(4, 10) for k in range(1, n // 2 + 1)]


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def load_references(folder):
    tables = {}
    for name in ("rates", "photon-helicity-rates"):
        path = folder / (name + ".tsv")
        if not path.is_file():
            path = path.with_suffix(".tsv.gz")
        if not path.is_file():
            raise ValueError(f"Missing independent fixture {name}.tsv or {name}.tsv.gz in {folder}. "
                             "Supply the reference directory or explicitly use --no-reference for timings alone.")
        rows = {}
        for row in read_table(path):
            key = (int(row["legs"]), int(row["pairs"]), int(row["seed"]))
            if name == "photon-helicity-rates":
                key += (int(row["all_incoming_mask"]),)
            if key in rows:
                raise ValueError(f"Duplicate reference point {key} in {path}")
            rows[key] = row
        tables[name] = rows
    return tables


def relative_error(actual, reference):
    reference = float(reference)
    if not math.isfinite(actual) or not math.isfinite(reference):
        raise ValueError("Nonfinite rate in model evaluation or independent reference")
    scale = max(abs(actual), abs(reference))
    return abs(actual - reference) / scale if scale else 0.0


def measured_case(args, program, module, n, k, model, references):
    output = args.output / "measurements"
    output.mkdir(exist_ok=True)
    tag = f"{n}-{k}-{model}"
    first = 900013 + 1000 * (n - 4) + 100 * k
    count = 24 if n < 8 or (n, k) == (8, 1) else 2
    if args.points is not None:
        count = min(count, args.points)
    repeats = 32 if n <= 5 else 8 if n == 6 else 1
    rates = output / (tag + ".tsv")
    helicities = output / (tag + ".helicities.tsv")
    command = [args.output / "build" / "qed-timing", module, n, k, model, first, count, repeats, helicities]
    print(f"Model {model}, {n} legs, {k} charged pairs, {count} phase-space points", flush=True)
    with rates.open("w") as stream:
        result = subprocess.run(list(map(str, command)), check=True, stdout=stream,
                                stderr=subprocess.PIPE, text=True)
    peak_rss = next(int(line.split()[1]) for line in result.stderr.splitlines()
                    if line.startswith("peak_rss_bytes "))
    sample, masks = read_table(rates), read_table(helicities)
    expected = {(n, k, seed) for seed in range(first, first + count)}
    expected_masks = {key + (mask,) for key in expected for mask in range(1 << (n - 2 * k))}
    times, mg_errors, ch_errors, polarized_errors = [], [], [], []
    for row in sample:
        key = (int(row["legs"]), int(row["pairs"]), int(row["seed"]))
        if key not in expected:
            raise ValueError(f"Unexpected or duplicate inclusive point {key} in {rates.name}")
        expected.remove(key)
        times.append(float(row["seconds"]))
        if references:
            if key not in references["rates"]:
                raise ValueError(f"Missing independent inclusive reference {key}")
            ref = references["rates"][key]
            actual = float(row["rate"])
            mg_errors.append(relative_error(actual, ref["mg_rate"]))
            if ref["calchep_rate"]:
                ch_errors.append(relative_error(actual, ref["calchep_rate"]))
    for row in masks:
        key = (int(row["legs"]), int(row["pairs"]), int(row["seed"]), int(row["all_incoming_mask"]))
        if key not in expected_masks:
            raise ValueError(f"Unexpected or duplicate photon helicity {key} in {helicities.name}")
        expected_masks.remove(key)
        if references:
            if key not in references["photon-helicity-rates"]:
                raise ValueError(f"Missing independent photon-helicity reference {key}")
            ref = references["photon-helicity-rates"][key]
            polarized_errors.append(relative_error(float(row["massive_spin_sum_raw"]), ref["massive_spin_sum_raw"]))
    if expected or expected_masks or (ch_errors and len(ch_errors) != count):
        raise ValueError(f"Incomplete sample or reference set for {tag}")
    return dict(legs=n, pairs=k, model=model, points=count, repeats=repeats,
                helicity_comparisons=len(polarized_errors), median_ms=1000 * median(times),
                generated_cpp_bytes=program.stat().st_size, generated_cpp_sha256=file_hash(program),
                compiled_module_bytes=module.stat().st_size, compiled_module_sha256=file_hash(module),
                peak_rss_bytes=peak_rss, max_rel_mg_inclusive=max(mg_errors, default=None),
                max_rel_native_ch_inclusive=max(ch_errors, default=None),
                max_rel_mg_polarized=max(polarized_errors, default=None))


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spinas", required=True, type=Path, help="SPINAS checkout with a long-double build")
    parser.add_argument("--spinas-library", type=Path, help="use this SPINAS library instead of searching its build directory")
    parser.add_argument("--models", type=Path, default=REPOSITORY / "models", help="QED model directory")
    parser.add_argument("--hepcat-root", type=Path, default=REPOSITORY, help="native HEPCAT checkout")
    parser.add_argument("--hepcat-library", type=Path, help="reuse this matching native HEPCAT library")
    parser.add_argument("--output", type=Path, default=REPOSITORY / "tests/results/qed-model-rates")
    parser.add_argument("--model", action="append", choices=[4, 5], type=int, help="repeat to select both")
    parser.add_argument("--family", nargs=2, type=int, action="append", metavar=("LEGS", "PAIRS"))
    parser.add_argument("--points", type=int, help="cap the number of measured points for a smoke test")
    reference = parser.add_mutually_exclusive_group()
    reference.add_argument("--references", type=Path, default=SOURCE / "reference")
    reference.add_argument("--no-reference", action="store_true", help="time only, without a validation result")
    return parser.parse_args()


def main():
    args = parse_args()
    if sys.platform not in ("darwin", "linux"):
        raise ValueError("Supported systems are macOS and Linux")
    if args.points is not None and args.points <= 0:
        raise ValueError("--points must be positive")
    models = sorted(set(args.model or (4, 5)))
    families = sorted(set(map(tuple, args.family or ALL_FAMILIES)))
    if any(family not in ALL_FAMILIES for family in families):
        raise ValueError("Choose 4 to 9 external legs and at least one charged pair")
    refs = None if args.no_reference else load_references(args.references.resolve())
    args.output = args.output.resolve()
    if args.output == SOURCE or SOURCE in args.output.parents:
        raise ValueError("Choose an output folder outside the benchmark source directory")
    args.output.mkdir(parents=True, exist_ok=True)
    programs = args.output / "programs"
    programs.mkdir(exist_ok=True)
    build = args.output / "build"
    compiler = os.environ.get("CXX", "c++")
    configure = [
        "cmake", "-S", SOURCE, "-B", build, "-DCMAKE_BUILD_TYPE=Release",
        f"-DCMAKE_CXX_COMPILER={compiler}", f"-DHEPCAT_ROOT={args.hepcat_root.resolve()}",
        f"-DSPINAS_ROOT={args.spinas.resolve()}",
        f"-DHEPCAT_LIBRARY={args.hepcat_library.resolve() if args.hepcat_library else ''}",
    ]
    if args.spinas_library:
        configure.append(f"-DSPINAS_LIBRARY={args.spinas_library.resolve()}")
    else:
        configure.extend(["-U", "SPINAS_LIBRARY", "-U", "SPINAS_INCLUDE_DIR"])
    subprocess.run(configure, check=True)
    subprocess.run(["cmake", "--build", build, "--target", "qed-generate", "qed-timing",
                    "--parallel", "2"], check=True)
    model_dir = args.models.resolve()
    manifest = {
        "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
        "platform": platform.platform(),
        "references_checked": bool(refs),
        "inputs_sha256": {f"amps{m}.mdl": file_hash(model_dir / f"amps{m}.mdl") for m in models},
        "cases": [],
    }
    for model in models:
        generate = [build / "qed-generate", model_dir, str(model), programs]
        if families == ALL_FAMILIES:
            subprocess.run(generate, check=True)
        else:
            for n, k in families:
                subprocess.run(generate + [str(n), str(k)], check=True)
    cases = [(n, k, m) for n, k in families for m in models]
    modules = {}
    # Finish compilation before measuring the first case.
    for n, k, m in cases:
        source = programs / f"{n}-{k}-{m}.cpp"
        module = source.with_suffix(".dylib" if sys.platform == "darwin" else ".so")
        flags = ["-dynamiclib"] if sys.platform == "darwin" else ["-shared", "-fPIC"]
        subprocess.run([compiler, "-O2", "-std=c++17", *flags, source, "-o", module], check=True)
        modules[n, k, m] = (source, module)
    for n, k, m in cases:
        source, module = modules[n, k, m]
        case = measured_case(args, source, module, n, k, m, refs)
        manifest["cases"].append(case)
        (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if not refs:
        print("Timings are available. Independent comparisons were disabled.")
        return 0
    failed = [case for case in manifest["cases"] if any(
        value is not None and value > 1e-7 for key, value in case.items() if key.startswith("max_rel_"))]
    print(f"{len(cases) - len(failed)} of {len(cases)} family/model comparisons passed at 1e-7.")
    return bool(failed)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(f"QED model benchmark failed: {error}")
