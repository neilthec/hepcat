#!/usr/bin/env python3
"""Compare the signed complex value of each stored QED model row with independent tree amplitudes."""
import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path

SOURCE = Path(__file__).resolve().parent
REPO = SOURCE.parents[2]
FAMILIES = [(n, k) for n in range(4, 10) for k in range(1, n // 2 + 1)]


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            sha.update(chunk)
    return sha.hexdigest()


def run(*words, **kwargs):
    return subprocess.run(list(map(str, words)), check=True, **kwargs)


def positive(text):
    number = int(text)
    if number <= 0:
        raise argparse.ArgumentTypeError("expected a positive number")
    return number


def setup(args):
    output = args.output.resolve()
    if SOURCE == output or SOURCE in output.parents:
        raise ValueError("Choose an output folder outside the benchmark sources")
    build, programs = output / "build", output / "programs"
    programs.mkdir(parents=True, exist_ok=True)
    compiler = os.environ.get("CXX", "c++")
    configure = ["cmake", "-S", SOURCE, "-B", build, "-DCMAKE_BUILD_TYPE=Release",
                 f"-DCMAKE_CXX_COMPILER={compiler}", f"-DHEPCAT_ROOT={args.hepcat_root.resolve()}",
                 f"-DSPINAS_ROOT={args.spinas.resolve()}",
                 f"-DHEPCAT_LIBRARY={args.hepcat_library.resolve() if args.hepcat_library else ''}"]
    if args.spinas_library:
        configure.append(f"-DSPINAS_LIBRARY={args.spinas_library.resolve()}")
    else:
        configure.extend(["-U", "SPINAS_LIBRARY", "-U", "SPINAS_INCLUDE_DIR"])
    run(*configure)
    run("cmake", "--build", build, "--target", "qed-signed-native", "qed-signed-batch",
        "qed-signed-replay", "qed-generate", "--parallel", "2")
    return output, build, programs, compiler


def read_case(result):
    values = result.stdout.strip().split("\t")
    n, k, h, m, first, count = map(int, values[:6])
    worst, worst_seed, nflags = float(values[6]), int(values[7]), int(values[8])
    if not (first <= worst_seed < first + count) or nflags < 0:
        raise ValueError("Invalid maximum or flag count")
    flags = []
    for line in result.stderr.splitlines():
        record = line.split()
        if record[:1] != ["FLAG"] or tuple(map(int, record[1:5])) != (n, k, h, m):
            raise ValueError(f"Unrecognized signed-driver diagnostic: {line}")
        seed, value = int(record[5]), float(record[6])
        if not first <= seed < first + count:
            raise ValueError(f"Invalid flagged seed: {seed}")
        flags.append((seed, value))
    if nflags != len(flags) or nflags != len(set(seed for seed, _ in flags)):
        raise ValueError("Missing or duplicate flagged events")
    return dict(legs=n, pairs=k, negatives=h, model=m, first_seed=first, points=count,
                max_raw_relative=worst, worst_seed=worst_seed, raw_flags=nflags,
                worst_model=list(map(float, values[9:11])), worst_dirac=list(map(float, values[11:13])),
                flags=flags, replays=[])


def validate(args, output, build, programs, compiler, families, models):
    source = args.models.resolve()
    native_source = args.hepcat_root.resolve() / "csource"
    binaries = [build / name for name in ("qed-signed-native", "qed-signed-batch", "qed-signed-replay")]
    inputs = {
        "inputs_sha256": {f"amps{m}.mdl": digest(source / f"amps{m}.mdl") for m in models},
        "driver_sha256": {p.name: digest(p) for p in binaries},
        "native_sources_sha256": {n: digest(native_source / n) for n in
                                  ("validation_dirac_current.hpp", "validation_numeric.cpp",
                                   "validation_precision_chart.cpp")},
        "model_generator_sha256": digest(build / "rate-tools/qed-generate"),
        "points_per_row": args.points,
    }
    context = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode("utf-8")).hexdigest()[:20]
    cases = output / "signed-rows" / context
    cases.mkdir(parents=True, exist_ok=True)
    (cases / "provenance.json").write_text(json.dumps(inputs, indent=2) + "\n")
    results = []
    for n, k in families:
        first = 3140000000 + 1000000*n + 100000*k
        modules = {}
        if n >= 7:
            for m in models:
                run(build / "rate-tools/qed-generate", source, m, programs, n, k,
                    stdout=subprocess.DEVNULL)
                cpp = programs / f"{n}-{k}-{m}.cpp"
                module = cpp.with_suffix(".dylib" if sys.platform == "darwin" else ".so")
                flags = ["-dynamiclib"] if sys.platform == "darwin" else ["-fPIC", "-shared"]
                run(compiler, "-O2", "-std=c++17", *flags, cpp, "-o", module)
                modules[m] = (module, digest(cpp))
        for h in range(n-2*k+1):
            refcache = cases / f"dirac-{n}-{k}-{h}.bin"
            for m in models:
                receipt = cases / f"{n}-{k}-{h}-{m}.json"
                if receipt.exists():
                    data = json.loads(receipt.read_text())
                else:
                    if n <= 6:
                        cmd = [binaries[0], source, n, k, m, h, h, first, args.points]
                    else:
                        cmd = [binaries[1], modules[m][0], n, k, m, h, first, args.points, 2, refcache]
                    data = read_case(run(*cmd, capture_output=True, text=True))
                    if n >= 7:
                        data["module_source_sha256"] = modules[m][1]
                    if data["flags"]:
                        flagged = [seed for seed, _ in data["flags"]]
                        replay = run(binaries[2], source, n, k, h, m, *flagged,
                                     capture_output=True, text=True)
                        for line in replay.stdout.splitlines():
                            cells = line.split("\t")
                            if tuple(map(int, cells[:4])) != (n,k,h,m):
                                raise ValueError("Unexpected precision replay")
                            data["replays"].append((int(cells[4]), float(cells[5])))
                        if [seed for seed, _ in data["replays"]] != flagged:
                            raise ValueError("Missing or duplicate precision replay")
                    partial = receipt.with_suffix(".partial")
                    partial.write_text(json.dumps(data, indent=2) + "\n")
                    partial.replace(receipt)
                if (data["legs"], data["pairs"], data["negatives"], data["model"],
                    data["first_seed"], data["points"]) != (n,k,h,m,first,args.points):
                    raise ValueError(f"Unexpected saved row {receipt}")
                data["failed_after_replay"] = sum(not math.isfinite(x) or x > 1e-7 for _, x in data["replays"])
                print(f"{n} legs, {k} pairs, {h} negative, model {m}: "
                      f"{args.points} points, max {data['max_raw_relative']:.6g}, "
                      f"{data['raw_flags']} raw flags, {data['failed_after_replay']} unresolved", flush=True)
                results.append(data)
            if refcache.exists():
                refcache.unlink()
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spinas", type=Path, required=True, help="SPINAS checkout, built with long double")
    parser.add_argument("--spinas-library", type=Path)
    parser.add_argument("--models", type=Path, default=REPO / "models")
    parser.add_argument("--hepcat-root", type=Path, default=REPO)
    parser.add_argument("--hepcat-library", type=Path)
    parser.add_argument("--output", type=Path, default=REPO / "tests/results/qed-signed")
    parser.add_argument("--family", type=int, nargs=2, action="append", metavar=("LEGS","PAIRS"))
    parser.add_argument("--model", type=int, choices=(4,5), action="append")
    parser.add_argument("--points", type=positive, default=100000)
    args = parser.parse_args()
    families = sorted(set(map(tuple, args.family))) if args.family else FAMILIES
    if not set(families) <= set(FAMILIES):
        parser.error("Unsupported family")
    models = sorted(set(args.model or (4,5)))
    output, build, programs, compiler = setup(args)
    rows = validate(args, output, build, programs, compiler, families, models)
    columns = ("legs","pairs","negatives","model","first_seed","points","max_raw_relative",
               "worst_seed","raw_flags","failed_after_replay")
    with (output/"signed-summary.tsv").open("w") as f:
        writer = csv.DictWriter(f, columns, extrasaction="ignore", delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return int(any(r["failed_after_replay"] for r in rows))


if __name__ == "__main__":
    sys.exit(main())
