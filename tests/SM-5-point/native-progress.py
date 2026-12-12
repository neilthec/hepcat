"""Summarize the retained native five-point calculations across run directories."""
import argparse
import collections
import csv
from decimal import Decimal, DecimalException, localcontext
import hashlib
import itertools
import json
import queue
import re
import subprocess
import sys
import threading
import tempfile
import time
from pathlib import Path


def native_pass(directory, case, points):
    expression = directory / (case + ".expr")
    if not expression.is_file() or not expression.stat().st_size:
        return False
    checks = directory / (case + ".checks.tsv")
    if not checks.is_file():
        return False
    lines = checks.read_text().splitlines()
    if not lines or not re.fullmatch(r"seed \d+, points \d+", lines[0]):
        return False
    requested = int(lines[0].split()[-1])
    if requested < points:
        return False
    numeric = set()
    intrinsic = set()
    for line in lines[1:]:
        fields = line.split("\t")
        if fields[0] in ("FinalReduction", "Feynman"):
            if len(fields) < 4 or fields[1:4] != ["PASS", str(requested), "0"]:
                return False
            numeric.add(fields[0])
        elif len(fields) < 3 or fields[2] != "PASS":
            return False
        else:
            intrinsic.add(fields[0])
    return "Feynman" in numeric and {"Reference", "Physical", "HighEnergy", "Spurious"} <= intrinsic


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def chart_rows_match(chart, raw, inputs):
    """Recompute both residuals for every original point, including tiny amplitudes."""
    def relative(x, y):
        scale = max(x, y)
        return float(abs(x - y) / scale) if scale else 0.0

    with raw.open(newline="") as stream:
        original = {int(r["point"]): (float(r["hepcat"]), float(r["calchep"]))
                    for r in csv.DictReader(stream)}
    with inputs.open(newline="") as stream:
        indices = [int(r["point"]) for r in csv.DictReader(stream)]
    count = chart["RequestedPoints"]
    if (len(original) != count or len(indices) != count or set(indices) != original.keys()
            or len(chart["Rows"]) != count or digest(inputs) != chart["InputSHA256"]):
        return False
    maxima = [0.0, 0.0, 0.0]
    with localcontext() as ctx:
        ctx.prec = 80
        for row in chart["Rows"]:
            index = row["Point"]
            if type(index) is not int or index not in original:
                return False
            values = [Decimal(row[key]) for key in
                      ("RawSPINAS", "RawCalcHEP", "UnprojectedCalcHEP", "SPINAS", "CalcHEP")]
            if not all(x.is_finite() and x >= 0 for x in values):
                return False
            native, reference, _, left, right = values
            if original.pop(index) != (float(native), float(reference)):
                return False
            err, change = relative(left, right), relative(left, native)
            shift = row["ComponentChangeOverECM"]
            if (err != row["RelativeError"] or change != row["RawToRefinedSPINASRelativeChange"]
                    or not 0 <= shift <= chart["ComponentChangeLimitOverECM"]):
                return False
            maxima = list(map(max, maxima, (err, change, shift)))
    return maxima == [chart["MaximumRelativeError"], chart["MaximumSPINASRelativeChange"],
                      chart["MaximumComponentChangeOverECM"]]


def precision_pass(replay, outliers, seed, directory, *, replay_dir=None):
    try:
        return _precision_pass(replay, outliers, seed, directory, replay_dir or directory)
    except (OSError, KeyError, TypeError, ValueError, OverflowError, DecimalException, csv.Error):
        return False


def _precision_pass(replay, outliers, seed, directory, replay_dir):
    raw = directory / "calchep-outliers.csv"
    if replay.get("SchemaVersion", 1) >= 2 or "SourceOutliersSHA256" in replay:
        if replay["SourceOutliersSHA256"] != digest(raw):
            return False
    wide = replay["Results"]["GCC128"]
    native = replay["Results"]["Native"]
    if not (replay["Status"] == "PRECISION_REPLAY_PASS" and replay["NativeControlReproducesCapture"]
            and replay["Seed"] == seed and replay["Points"] == outliers > 0
            and 0 <= replay["RelativeTolerance"] <= 1e-7
            and native["Points"] == native["OriginalBitMatches"] == outliers and not native["Errors"]
            and wide["MantissaBits"] == 113 and wide["REALBytes"] == 16
            and wide["Points"] == outliers and not wide["Errors"]):
        return False
    if (wide["Status"] == "PASS" and not wide["Mismatches"]
            and 0 <= wide["MaximumRelativeError"] <= replay["RelativeTolerance"]):
        return True
    chart = replay.get("SameChartReplay", {})
    # Older chart receipts predate shared parameter rounding and its hash.
    if "SharedInputMantissaBits" in chart or "ParametersSHA256" in chart or replay.get("SchemaVersion", 1) >= 2:
        if chart["SharedInputMantissaBits"] != 53 or chart["ParametersSHA256"] != replay["ParametersSHA256"]:
            return False
    return (chart.get("Status") == "PASS" and chart["RequestedPoints"] == chart["ComparedPoints"] == outliers
            and chart["Seed"] == seed
            and chart["SPINASMantissaBits"] == chart["CalcHEPMantissaBits"] == 113
            and chart["Mismatches"] == chart["Errors"] == 0
            and chart["RelativeTolerance"] == replay["RelativeTolerance"]
            and chart["MaximumRelativeError"] <= chart["RelativeTolerance"]
            and chart["MaximumSPINASRelativeChange"] <= chart["RelativeTolerance"]
            and 0 <= chart["MaximumComponentChangeOverECM"] <= chart["ComponentChangeLimitOverECM"]
            <= 16 * sys.float_info.epsilon
            and chart["SPINASInputSHA256"] == chart["CalcHEPInputSHA256"] == chart["InputSHA256"]
            and chart["SourceOutliersSHA256"] == digest(raw)
            and chart_rows_match(chart, raw, replay_dir / "calchep-chart.csv"))


def external_status(directory, family, points, resumed=False, precision_paths=None):
    mg = json.loads((directory / "madgraph-comparison.json").read_text())
    rows = mg.get("Rows", [])
    fixed = [tuple(r["Helicities"]) for r in rows if r.get("Kind") == "FixedHelicity"]
    variable = family["MasslessBosonLegs"]  # One-based locations of the photons and gluons.
    expected = set(itertools.product((-2, 2), repeat=len(variable)))
    if any(len(h) != 5 for h in fixed):
        return None
    projections = {tuple(h[i - 1] for i in variable) for h in fixed}
    if (not mg.get("Passed") or projections != expected or len(fixed) != len(expected)
            or len(rows) != len(fixed) + 1 or len(fixed) != len(set(fixed))
            or sum(r.get("Kind") == "PolarizationSum" for r in rows) != 1):
        return None
    if any(not r.get("Passed") or r["ComparedPoints"] < points
           or r["ComparedPoints"] != r["RequestedPoints"] or r["Mismatches"] or r["EvaluationErrors"]
           for r in rows):
        return None
    ch = (directory / "calchep-comparison.log").read_text()
    counts = re.search(r"^Points requested/generated/compared: (\d+)/(\d+)/(\d+)$", ch, re.M)
    errors = re.search(r"^Mismatches/errors: (\d+)/(\d+)$", ch, re.M)
    if (not counts or len(set(counts.groups())) != 1 or int(counts[1]) < points
            or not errors or errors[2] != "0"):
        return None
    if errors[1] == "0" and "Amplitude validation: PASS" in ch:
        return None if resumed else "PASS"
    seed_line = re.search(r"^Seed: (\d+)$", ch, re.M)
    if not seed_line or int(seed_line[1]) != mg.get("Seed") or not int(errors[1]):
        return None
    seed = int(seed_line[1])
    if not resumed:
        summary = directory / "calchep-precision.json"
        replay = json.loads(summary.read_text())
        if precision_pass(replay, int(errors[1]), seed, directory):
            if precision_paths is not None:
                precision_paths[directory] = summary
            return "PASS_AFTER_REPLAY"
        return None
    # A long replay can finish after the original process closed its ledger.
    # Bind the evidence to that export, its exact outlier file and its seed.
    # Preserve the original failed row and require the independent MG pass.
    export = directory / "spinas"
    manifest = "calchep-replay.json" if (export / "calchep-replay.json").is_file() else "manifest.json"
    sources = {p.name for pattern in ("*.cpp", "*.hpp") for p in export.glob(pattern)} | {manifest}
    for summary in sorted((export / "build").glob("precision-*/precision-summary.json")):
        try:
            replay = json.loads(summary.read_text())
            hashes = replay["ExportSourcesSHA256"]
            if (not precision_pass(replay, int(errors[1]), seed, directory, replay_dir=summary.parent)
                    or set(hashes) != sources
                    or hashes[manifest] != replay["ManifestSHA256"]
                    or any(Path(name).name != name or digest(export / name) != val for name, val in hashes.items())
                    or digest(summary.parent / "supplied-points.csv") != digest(directory / "calchep-outliers.csv")
                    or digest(summary.parent / "points.csv") != replay["PointsSHA256"]
                    or digest(summary.parent / "parameters.csv") != replay["ParametersSHA256"]):
                continue
            if precision_paths is not None:
                precision_paths[directory] = summary
            return "PASS_AFTER_REPLAY"
        except (OSError, KeyError, ValueError, TypeError):
            continue
    return None


def collect(results, families, points, sources=None, precision_paths=None):
    native, full = set(), {}
    def record(case, directory, size, status=None):
        rank = (status is None, size)
        if case not in sources or rank < sources[case][0]:
            sources[case] = (rank, directory, status)

    for ledger in sorted(results.glob("run-*/results.tsv")):
        with ledger.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        by_name = collections.defaultdict(set)
        scores = {}
        for row in rows:
            if row.get("status") == "NATIVE_PASS":
                by_name[row["family"]].add(row["id"])
                if sources is not None:
                    scores[row["id"]] = (int(row.get("complexity", row.get("weight_or_calchep_status"))),
                                         int(row.get("leaves", row.get("leaves_or_madgraph_status"))))
        for name, cases in by_name.items():
            if name not in families:
                continue
            family = families[name]
            directory = ledger.parent / family["ID"]
            retained = {c for c in cases if native_pass(directory, c, points)}
            native.update(retained)
            if sources is not None:
                for c in retained:
                    record(c, directory, scores[c])
            if retained != set(family["CaseIDs"]):
                continue
            labeled = {r["id"] for r in rows if r.get("family") == name and r.get("status") == "LABELED_PASS"}
            labeled.update(p.stem for p in directory.glob("labeled-*.particles"))
            if any(not (directory / (key + ".particles")).is_file() or not native_pass(directory, key, points)
                   for key in labeled):
                continue
            external = [r for r in rows if r.get("id") == family["ID"] and r.get("madgraph_exit") == "0"]
            passed = any(r["status"] == "EXTERNAL_PASS" and r["calchep_exit"] == "0" for r in external)
            replayable = any(r["status"] == "EXTERNAL_FAILED" and r["calchep_exit"] == "3" for r in external)
            if not passed and not replayable:
                continue
            try:
                status = external_status(directory, family, points, resumed=not passed, precision_paths=precision_paths)
            except (OSError, KeyError, ValueError):
                continue
            if status:
                full[name] = (status, directory)
                if sources is not None:
                    for c in retained:
                        record(c, directory, scores[c], status)
    return native, full


def run_family(command, stage_seconds):
    if stage_seconds is None:
        return subprocess.run(command).returncode
    stages = {"Check constructive symmetry partners", "Generate and reduce", "Complete factorization", "Complete high energy and reduce"}
    lines = queue.Queue()
    with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, bufsize=1) as process:
        def read_lines():
            try:
                for line in process.stdout:
                    lines.put(line)
            finally:
                lines.put(None)

        reader = threading.Thread(target=read_lines, daemon=True)
        reader.start()
        deadline = None
        try:
            while True:
                try:
                    timeout = None if deadline is None else max(0, deadline - time.monotonic())
                    line = lines.get(timeout=timeout)
                except queue.Empty:
                    process.terminate()
                    print(f"Construction time limit reached during {stage}. Family remains open.", flush=True)
                    return 124
                if line is None:
                    return process.wait()
                print(line, end="", flush=True)
                if line.strip() in stages:
                    stage = line.strip()
                    deadline = time.monotonic() + stage_seconds
                elif line.strip() == "Validate":
                    deadline = None
        finally:
            if process.poll() is None:
                process.terminate()
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
            reader.join()


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=here.parent / "results/spinas-output/SM-5-point")
    parser.add_argument("--points", type=int, default=100000)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--pending", action="store_true", help="List the outstanding export families")
    action.add_argument("--catalog", type=Path, metavar="FILE", help="Write one row per case with its best verified expression and check reports")
    action.add_argument("--run-pending", type=Path, metavar="EXECUTABLE",
                        help="Run the C++ constructor on each outstanding family, one at a time")
    parser.add_argument("--native-only", action="store_true",
                        help="With --run-pending, construct and check only the individual cases still missing signed native checks")
    parser.add_argument("--sector", help="Select one notebook sector")
    parser.add_argument("--stage-seconds", type=int, metavar="SECONDS",
                        help="Move on if one construction stage exceeds this time. Validation runs to completion.")
    parser.add_argument("--seed", type=int, help="Use a reproducible seed for new calculations")
    parser.add_argument("--cmake", type=Path, help="CMake executable for the external checks")
    parser.add_argument("--calchep", type=Path, help="CalcHEP installation")
    parser.add_argument("--madgraph", type=Path, help="MadGraph installation")
    parser.add_argument("--spinas", type=Path, help="SPINAS checkout")
    args = parser.parse_args()
    if args.native_only and not args.run_pending:
        parser.error("--native-only requires --run-pending")
    if args.points < 10000:
        parser.error("Use at least 10,000 points")
    inventory = json.loads((here / "inventory.json").read_text())
    families = {f["ExportName"]: f for f in inventory["Families"]}
    if args.sector:
        families = {n: f for n, f in families.items() if f["Sector"] == args.sector}
        if not families:
            parser.error("Unknown sector " + args.sector)
    sources = {} if args.catalog else None
    if args.catalog:
        precision_paths = {}
        native, full = collect(args.results, families, args.points, sources, precision_paths)
        family_names = {f["ID"]: name for name, f in families.items()}
        with tempfile.TemporaryDirectory(dir=args.catalog.parent) as staging:
            temporary = Path(staging) / "catalog.tsv"
            with temporary.open("w", newline="") as stream:
                table = csv.writer(stream, delimiter="\t")
                table.writerow(("case", "family", "particles", "status", "complexity", "leaves", "formula", "native_checks", "calchep", "madgraph", "calchep_precision"))
                for case in inventory["Cases"]:
                    if case["FamilyID"] not in family_names:
                        continue
                    key = case["ID"]
                    row = [key, family_names[case["FamilyID"]], ",".join(case["Particles"])]
                    if key not in sources:
                        table.writerow(row + ["PENDING"] + [""] * 7)
                        continue
                    (_, size), path, status = sources[key]
                    table.writerow(row + [status or "NATIVE_PASS", *size, path / (key + ".txt"), path / (key + ".checks.tsv"),
                                          path / "calchep-comparison.log" if status else "",
                                          path / "madgraph-comparison.json" if status else "", precision_paths.get(path, "")])
            temporary.replace(args.catalog)
    else:
        native, full = collect(args.results, families, args.points)
    pending = [f for n, f in families.items() if n not in full]
    if args.stage_seconds is not None and (not args.run_pending or args.stage_seconds < 1):
        parser.error("--stage-seconds requires --run-pending and a positive number of seconds")
    if args.run_pending:
        runner = args.run_pending.resolve(strict=True)
        command = [str(runner), "--root", str(here.parents[1]), "--output", str(args.results.resolve()),
                   "--workers", "1", "--points", str(args.points)]
        for key in ("seed", "cmake", "calchep", "madgraph", "spinas"):
            value = getattr(args, key)
            if value is not None:
                command.extend(["--" + key, str(value)])
        if args.native_only:
            missing = [(name, f, case) for name, f in families.items() for case in f["CaseIDs"] if case not in native]
            failed = 0
            for index, (name, family, case) in enumerate(missing, 1):
                verified, _ = collect(args.results, {name: family}, args.points)
                if case in verified:
                    continue
                print(f"Constructing and checking case {index}/{len(missing)}   {name}   {case}", flush=True)
                if run_family([*command, "--native-only", "--case", case], args.stage_seconds):
                    print(f"Signed checks remain open for {case}.", flush=True)
                    failed += 1
            return int(failed != 0)
        failed = 0
        attempted = 0
        for index, family in enumerate(pending, 1):
            name = family["ExportName"]
            # A long sweep can outlive another run or a verified precision replay.
            # Read its evidence just before starting another 100,000-point run.
            _, verified = collect(args.results, {name: family}, args.points)
            if name in verified:
                continue
            print(f"\nFamily {index}/{len(pending)}   {family['Sector']}   {name}", flush=True)
            attempted += 1
            code = run_family([*command, "--family", family["ID"]], args.stage_seconds)
            if code:
                failed += 1
                print(f"Family remains open (exit {code}).", flush=True)
        print(f"{attempted} families attempted, {failed} remain open from these attempts.")
        return int(failed != 0)
    if args.pending:
        for family in pending:
            print(family["Sector"], family["ExportName"], family["ID"], sep="\t")
        return
    print(f"Retained native SM five-point results with at least {args.points:,} numerical points")
    print(f"{'Sector':26s} {'Signed':>7s} {'All checks':>11s} {'Cases':>6s} {'Families passed/total':>23s}")
    sectors = collections.defaultdict(list)
    for f in families.values():
        sectors[f["Sector"]].append(f)
    for sector, group in [*sectors.items(), ("Total", list(families.values()))]:
        cases = {c for f in group for c in f["CaseIDs"]}
        verified = [f for f in group if f["ExportName"] in full]
        both = sum(len(f["CaseIDs"]) for f in verified)
        print(f"{sector:26s} {len(cases & native):7d} {both:11d} {len(cases):6d}"
              f" {len(verified):16d}/{len(group)}")
    qualified = [name for name, (status, _) in full.items() if status == "PASS_AFTER_REPLAY"]
    if qualified:
        print("CalcHEP outliers passed a binary128 replay for " + ", ".join(sorted(qualified)))


if __name__ == "__main__":
    raise SystemExit(main())
