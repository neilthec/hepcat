#!/usr/bin/env python3
"""Paired forced-constructor comparison, one independent process per method."""
import argparse
import csv
import hashlib
import itertools
import json
import platform
import subprocess
import time
from collections import defaultdict
from pathlib import Path
from statistics import median

from campaign import file_digest, model_inputs, native_pass
from inventory import ROOT, inventory


# Focused examples cover scalar contact interactions, neutral and charged
# currents, color, transverse radiation, and massive vector self-interactions.
PILOT = (
    "h,h,h,h", "ne,Ne,nm,Nm", "u,U,C,c", "e,E,A.+,A.-", "Z,Z,W+,W-",
    "h,h,h,h,h", "ne,Ne,nm,Nm,h", "e,E,Z,h,h", "u,U,G.+,G.-,h", "W+,W-,W+,W-,h",
    "h,h,h,h,h,h", "ne,Ne,nm,Nm,nl,Nl", "ne,Ne,nm,Nm,l,L", "u,U,d,D,s,S",
)
MANIFEST_FIELDS = ("index", "case", "sector", "legs")
RESULT_FIELDS = ("index", "case", "sector", "legs", "points", "seed", "workers", "host", "inputs_sha256", "native_receipt_sha256",
                 "method", "final_method", "sewing_route", "block_products", "elementary_trees",
                 "status", "complexity", "construction_s", "construction_peak_bytes",
                 "validation_s", "construct_and_validate_s", "process_peak_bytes", "elapsed_s", "returncode",
                 "timeout_s", "validation_timeout_s", "failed_phase")


def cases(root, scope, counts):
    if scope == "pilot":
        for n, legs in enumerate(PILOT):
            if len(legs.split(",")) in counts:
                yield f"pilot{n + 1:02}", "pilot", legs
    else:
        for count in counts:
            for sector, family, helicity, legs, _ in inventory(root, count):
                # Include even helicities with no elementary tree. These can
                # be genuine zero amplitudes and must undergo signed checks.
                yield f"{family}_{helicity}", sector, legs


def write_manifest(a):
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with a.output.open("x", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(MANIFEST_FIELDS)
        for n, case in enumerate(cases(a.root, a.scope, a.legs)):
            writer.writerow((n, *case))


def write_replay_manifest(a):
    with a.manifest.open(newline="") as src, a.output.open("x", newline="") as dest:
        writer = csv.DictWriter(dest, MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in csv.DictReader(src, delimiter="\t"):
            for method in ("ordinary", "sewing"):
                receipt = a.previous / row["case"] / method / "result.json"
                if not receipt.is_file():
                    break
                result = read_measurement(receipt)
                if (result["status"] != "PASS" or result["legs"] != row["legs"]
                        or str(result["index"]) != row["index"] or result["method"] != method):
                    break
            else:
                continue
            writer.writerow(row)


def select_row(path, index):
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if int(row["index"]) == index:
                return row
    raise ValueError(f"No manifest row {index}")


def properties(path, keys):
    values = {}
    if path.exists():
        for line in path.read_text().splitlines():
            for prefix, name in keys.items():
                if line.startswith(prefix):
                    values[name] = line[len(prefix):]
    return values


def input_signature(root, binary):
    files = [("binary", binary)]
    for directory, numbers in (("models", (1, 2)), ("tests/reference-models/calchep", (1,))):
        for number in numbers:
            for path in model_inputs(root / directory, number):
                files.append((str(path.relative_to(root)), path))
    digest = hashlib.sha256()
    for name, path in files:
        digest.update(name.encode() + b"\0")
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
    return digest.hexdigest()


def timed_child(command, log, boundary, timeout, validation_timeout):
    """Give construction and validation separate clocks when requested."""
    with subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT) as child:
        phase = "construction"
        try:
            if validation_timeout is None:
                return child.wait(timeout=timeout), None
            last_absent = time.monotonic()
            deadline = last_absent + timeout
            while True:
                now = time.monotonic()
                try:
                    mtime = boundary.stat().st_mtime
                except FileNotFoundError:
                    last_absent = now
                else:
                    # Bound any filesystem clock skew to the last polling
                    # interval. Count time already spent validating within it.
                    transition = max(last_absent, now - max(0, time.time() - mtime))
                    if transition > deadline:
                        raise subprocess.TimeoutExpired(command, timeout)
                    phase = "validation"
                    return child.wait(timeout=max(0, transition + validation_timeout - now)), None
                remaining = deadline - now
                if remaining <= 0:
                    raise subprocess.TimeoutExpired(command, timeout)
                try:
                    return child.wait(timeout=min(0.25, remaining, validation_timeout)), None
                except subprocess.TimeoutExpired:
                    pass
        except subprocess.TimeoutExpired:
            child.kill()
            if validation_timeout is None and boundary.exists():
                phase = "validation"
            return child.wait(), phase
        except BaseException:
            child.kill()
            raise


def run_method(a, case, method, signature):
    output = a.output / case["case"] / method
    output.mkdir(parents=True, exist_ok=False)
    receipt, native = output / "result.json", output / "native"
    seed = a.seed + int(case["index"])
    validation_timeout = getattr(a, "validation_timeout", None)
    row = dict(case, points=a.points, seed=seed, workers=a.workers, method=method,
               timeout_s=a.timeout, validation_timeout_s=validation_timeout,
               status="INCOMPLETE", host=platform.node(), inputs_sha256=signature)
    command = [str(a.binary.resolve()), str(a.root.resolve()), str(native.resolve()), str(a.points),
               str(seed), str(a.workers), "--method", method, *case["legs"].split(",")]
    start = time.monotonic()
    boundary = native / "before-validation.txt"
    with (output / "run.log").open("w") as log:
        code, timed_out_phase = timed_child(command, log, boundary, a.timeout, validation_timeout)
    row["returncode"] = code
    status = native / "status"
    marker = status.read_text().strip() if status.exists() else ""
    if timed_out_phase:
        row["status"] = "TIMEOUT"
    elif code == 0 and marker == "NATIVE_PASS":
        row["status"] = ("PASS" if native_pass(native, case["legs"].split(","), a.points, seed)
                         else "INVALID_RECEIPT")
    elif marker in {"VALIDATION_FAIL", "VALIDATION_UNRESOLVED", "CONSTRUCTION_UNRESOLVED"}:
        row["status"] = marker
    else:
        row["status"] = "ERROR"
    if row["status"] != "PASS":
        row["failed_phase"] = timed_out_phase or ("validation" if boundary.exists() else "construction")
    row["elapsed_s"] = round(time.monotonic() - start, 6)
    if input_signature(a.root, a.binary) != signature:
        raise RuntimeError("Benchmark executable or models changed during the run")
    row.update(properties(boundary, {
        "Construction seconds ": "construction_s", "Construction peak RSS (bytes) ": "construction_peak_bytes"}))
    row.update(properties(native / "construction.txt", {
        "Method ": "final_method", "Expression complexity ": "complexity", "Validate\t": "validation_s",
        "Sewing route ": "sewing_route", "Sewn block products ": "block_products",
        "Sewn elementary trees ": "elementary_trees",
        "Total seconds ": "construct_and_validate_s", "Process peak RSS (bytes) ": "process_peak_bytes"}))
    if row["status"] == "PASS" and row.get("final_method") != method:
        row["status"] = "INVALID_RECEIPT"
        row["failed_phase"] = "validation"
    if row["status"] == "PASS":
        row["native_receipt_sha256"] = native_receipt_digest(native)
    pending = receipt.with_suffix(".tmp")
    pending.write_text(json.dumps(row, indent=2) + "\n")
    pending.replace(receipt)
    print(f"{case['case']}  {method}: {row['status']}  ({row['elapsed_s']:.3f} s)", flush=True)
    return row["status"] == "PASS"


def run_pair(a):
    case = select_row(a.manifest, a.index)
    signature = input_signature(a.root, a.binary)
    # Alternate first method across cases to avoid a systematic cache advantage.
    methods = ("ordinary", "sewing") if a.index % 2 else ("sewing", "ordinary")
    passed = [run_method(a, case, method, signature) for method in methods]
    return 0 if all(passed) else 1


def native_receipt_digest(native):
    digest = hashlib.sha256()
    for name in ("inputs.txt", "construction.txt", "amplitude.expr", "validation.txt", "status"):
        digest.update(name.encode() + b"\0" + file_digest(native / name).encode())
    return digest.hexdigest()


def read_measurement(path):
    row = json.loads(path.read_text())
    if row["status"] == "PASS":
        directory = path.parent
        method = directory.name
        native = directory / "native"
        recorded = properties(native / "construction.txt", {"Method ": "method"})
        if (row.get("case") != directory.parent.name or row.get("method") != method
                or row.get("final_method") != method or recorded.get("method") != method
                or not native_pass(native, row["legs"].split(","), row["points"], row["seed"])):
            row["status"] = "INVALID_RECEIPT"
        elif row.get("native_receipt_sha256") and row["native_receipt_sha256"] != native_receipt_digest(native):
            row["status"] = "INVALID_RECEIPT"
    return row


def external_family(a):
    """Replay one whole helicity family using only successful forced-method expressions."""
    target = select_row(a.manifest, a.index)
    def particles(row):
        return [leg.split(".")[0] for leg in row["legs"].split(",")]
    base = particles(target)
    with a.manifest.open(newline="") as stream:
        members = [r for r in csv.DictReader(stream, delimiter="\t") if particles(r) == base]
    labels = ["".join(leg[-1] for leg in r["legs"].split(",") if leg.endswith((".+", ".-"))) or "none"
              for r in members]
    count = sum(p in ("A", "G") for p in base)
    required = {"".join(signs) or "none" for signs in itertools.product("+-", repeat=count)}
    if set(labels) != required or len(labels) != len(required):
        raise ValueError("External comparisons need all labeled photon and gluon helicities in the manifest")
    sources = []
    for row in members:
        method_dir = a.output / row["case"] / a.method
        receipt = read_measurement(method_dir / "result.json")
        if (receipt["status"] != "PASS" or receipt["final_method"] != a.method
                or receipt["legs"] != row["legs"] or receipt["points"] < a.points):
            raise ValueError("Missing signed native pass for " + row["case"])
        sources.append((method_dir / "native").resolve())

    family = members[0]["case"]
    directory = a.output / "external" / family / a.method
    directory.mkdir(parents=True, exist_ok=False)
    native = directory / "native"
    native.mkdir()
    manifest = directory / "family.tsv"
    with manifest.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("sector", "family", "helicity", "legs"))
        for label, row, src in zip(labels, members, sources):
            (native / label).symlink_to(src, target_is_directory=True)
            writer.writerow((row["sector"], family, label, row["legs"]))
    command = [str(a.binary.resolve()), str(a.root.resolve()), str(manifest), family, str(native),
               str(directory / "report"), str(a.points), str(a.seed), str(a.workers)]
    if len(base) != 6:  # The six-point validator also works with older six-leg runs.
        command.append(str(len(base)))
    if a.with_calchep:
        command.append("--with-calchep")
    return subprocess.run(command).returncode


def summarize(a):
    rows = [read_measurement(path) for path in sorted(a.output.glob("*/*/result.json"))]
    with (a.output / "measurements.tsv").open("w", newline="") as out:
        writer = csv.DictWriter(out, RESULT_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda r: (int(r["index"]), r["method"])))
    pairs = {}
    for r in rows:
        pairs.setdefault(r["case"], {})[r["method"]] = r
    ratios = {}
    with (a.output / "ratios.tsv").open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("case", "legs", "sewing/ordinary construction time",
                         "sewing/ordinary construction peak RSS", "sewing/ordinary complete time"))
        for key, pair in pairs.items():
            if set(pair) != {"sewing", "ordinary"} or any(r["status"] != "PASS" for r in pair.values()):
                continue
            s, o = pair["sewing"], pair["ordinary"]
            if any(s[k] != o[k] for k in ("legs", "seed", "points", "workers", "inputs_sha256", "host")):
                raise ValueError(f"Incomparable methods for {key}")
            def ratio(field):
                if field in s and field in o and float(o[field]) > 0:
                    return float(s[field]) / float(o[field])
                return ""
            ratios[key] = tuple(ratio(f) for f in ("construction_s", "construction_peak_bytes", "construct_and_validate_s"))
            writer.writerow((key, s["legs"], *ratios[key]))
    if a.manifest:
        groups = defaultdict(list)
        with a.manifest.open(newline="") as stream:
            for case in csv.DictReader(stream, delimiter="\t"):
                nlegs = len(case["legs"].split(","))
                pair = pairs.get(case["case"], {})
                if any(str(r["index"]) != case["index"] or r["legs"] != case["legs"] or r["sector"] != case["sector"]
                       for r in pair.values()):
                    raise ValueError("Measurement conflicts with manifest for " + case["case"])
                for group in ((nlegs, case["sector"]), (nlegs, "All sectors")):
                    groups[group].append(case["case"])
        with (a.output / "coverage.tsv").open("w", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(("legs", "sector", "expected cases", "ordinary pass", "ordinary other", "ordinary missing",
                             "sewing pass", "sewing other", "sewing missing", "both pass",
                             "median sewing/ordinary construction time", "median sewing/ordinary construction peak RSS"))
            for (nlegs, sector), cases in sorted(groups.items()):
                counts = []
                for method in ("ordinary", "sewing"):
                    present = [pairs[c][method]["status"] for c in cases if method in pairs.get(c, {})]
                    passed = present.count("PASS")
                    counts.extend((passed, len(present) - passed, len(cases) - len(present)))
                paired = [ratios[c] for c in cases if c in ratios]
                def middle(i):
                    values = [r[i] for r in paired if r[i] != ""]
                    return median(values) if values else ""
                writer.writerow((nlegs, sector, len(cases), *counts, len(paired), middle(0), middle(1)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="task", required=True)
    manifest = commands.add_parser("manifest", help="write a fresh manifest (indexes start at zero)")
    manifest.add_argument("--root", type=Path, default=ROOT)
    manifest.add_argument("--scope", choices=("pilot", "all"), default="pilot")
    manifest.add_argument("--legs", nargs="+", type=int, choices=(4, 5, 6), default=[4, 5, 6])
    manifest.add_argument("--output", type=Path, required=True)
    replay = commands.add_parser("replay-manifest", help="select every previously incomplete pair, keeping its seed")
    for name in ("previous", "manifest", "output"):
        replay.add_argument("--" + name, type=Path, required=True)
    run = commands.add_parser("run", help="run one pair in a new case directory")
    run.add_argument("--root", type=Path, default=ROOT)
    run.add_argument("--binary", type=Path, required=True)
    run.add_argument("--manifest", type=Path, required=True)
    run.add_argument("--index", type=int, required=True)
    run.add_argument("--output", type=Path, required=True)
    run.add_argument("--points", type=int, default=100000)
    run.add_argument("--seed", type=int, default=861811)
    run.add_argument("--workers", type=int, default=1)
    run.add_argument("--timeout", type=int, default=3600, help="seconds per method, or for construction when --validation-timeout is set")
    run.add_argument("--validation-timeout", type=int, help="separate seconds for signed validation once construction finishes")
    external = commands.add_parser("external", help="validate a complete signed family with MadGraph and optional six-point CalcHEP")
    external.add_argument("--with-calchep", action="store_true", help="Include CalcHEP at six points, as at four and five")
    external.add_argument("--root", type=Path, default=ROOT)
    external.add_argument("--binary", type=Path, required=True, help="hepcat-sm-six-validate executable")
    external.add_argument("--manifest", type=Path, required=True)
    external.add_argument("--index", type=int, required=True, help="index of any member of the family")
    external.add_argument("--output", type=Path, required=True, help="directory holding the signed paired measurements")
    external.add_argument("--method", choices=("sewing", "ordinary"), default="sewing")
    external.add_argument("--points", type=int, default=100000)
    external.add_argument("--seed", type=int, default=961813)
    external.add_argument("--workers", type=int, default=1)
    summary = commands.add_parser("summarize", help="write absolute measurements and successful paired ratios")
    summary.add_argument("--output", type=Path, required=True)
    summary.add_argument("--manifest", type=Path, help="report sector coverage, including missing cases, and paired medians")
    a = parser.parse_args()
    if a.task == "manifest":
        if len(set(a.legs)) != len(a.legs):
            parser.error("Repeated multiplicity")
        write_manifest(a)
    elif a.task == "replay-manifest":
        write_replay_manifest(a)
    elif a.task in ("run", "external"):
        if a.task == "run" and a.validation_timeout is not None and a.validation_timeout <= 0:
            parser.error("--validation-timeout must be positive")
        if a.points < 10000 or min(a.seed, a.workers, getattr(a, "timeout", 1)) < 1 or a.index < 0:
            parser.error("Supply at least 10000 points, a nonnegative index, and positive seed/workers/timeout")
        return run_pair(a) if a.task == "run" else external_family(a)
    else:
        summarize(a)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
