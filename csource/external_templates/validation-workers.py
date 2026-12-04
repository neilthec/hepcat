"""Run disjoint ranges of one exported validator's seeded phase-space sample."""
import argparse
import csv
import json
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from pathlib import Path


def read_calchep(log, count, seed):
    lines = log.read_text().splitlines()
    expected = ["Amplitude validation: PASS", f"Seed: {seed}",
                f"Points requested/generated/compared: {count}/{count}/{count}",
                "Mismatches/errors: 0/0"]
    if any(line not in lines for line in expected):
        raise ValueError(f"Incomplete CalcHEP report in {log}")
    maximum, = [line.split(": ", 1)[1] for line in lines
                if line.startswith("Maximum relative/absolute error: ")]
    relative, absolute = map(Decimal, maximum.split("/"))
    if not all(x.is_finite() and x >= 0 for x in (relative, absolute)):
        raise ValueError(f"Invalid CalcHEP residual in {log}")
    return relative, absolute


def report_json(value):
    # Keep the native long-double residuals as JSON numbers on every platform.
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError("Nonfinite numerical report field")
        return str(value)
    if isinstance(value, dict):
        return "{" + ",".join(json.dumps(k) + ":" + report_json(v) for k, v in value.items()) + "}"
    if isinstance(value, list):
        return "[" + ",".join(map(report_json, value)) + "]"
    return json.dumps(value, allow_nan=False)


def merge_madgraph(parts, counts, total, seed, destination):
    reports = [json.loads(path.read_text(), parse_float=Decimal) for path in parts]
    first = reports[0]
    def key(row):
        return row["Kind"], tuple(row["Helicities"]), row["ExpectedExactZero"]
    keys = [key(row) for row in first["Rows"]]
    if not keys or len(set(keys)) != len(keys):
        raise ValueError("Invalid MadGraph helicity inventory")
    counters = ("Points", "RequestedPoints", "GeneratedPoints", "ComparedPoints")
    extrema = ("MaximumRelativeError", "MaximumAbsoluteError")
    for report, n in zip(reports, counts):
        if (report["Seed"] != seed or report["Passed"] is not True or report["Status"] != "PASS"
                or [key(row) for row in report["Rows"]] != keys):
            raise ValueError("Inconsistent MadGraph range reports")
        for row in report["Rows"]:
            if (row["Passed"] is not True or row["Status"] != "PASS" or row["FirstFailure"] is not None
                    or row["Mismatches"] or row["EvaluationErrors"] or any(row[k] != n for k in counters)
                    or not all(Decimal(row[k]).is_finite() and row[k] >= 0 for k in extrema)):
                raise ValueError("Incomplete MadGraph helicity comparison")
    for i, row in enumerate(first["Rows"]):
        for k in counters:
            row[k] = total
        for k in extrema:
            row[k] = max(report["Rows"][i][k] for report in reports)
    destination.write_text(report_json(first) + "\n")
    print("MadGraph helicity validation: PASS")
    print(f"Seed: {seed}\n{first['Message']}")
    for row in first["Rows"]:
        label = "Helicity " + " ".join(map(str, row["Helicities"])) if row["Helicities"] else "Polarization sum"
        print(f"  {label}: PASS; {total}/{total} points; max relative error {row['MaximumRelativeError']}; "
              f"max absolute error {row['MaximumAbsoluteError']}; mismatches 0; evaluation errors 0")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backend", choices=("calchep", "madgraph"))
    parser.add_argument("workers", type=int)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--points", required=True, type=int)
    parser.add_argument("--seed", required=True, type=int)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--report", type=Path)
    output.add_argument("--outliers", type=Path)
    options = parser.parse_args()
    calc = options.backend == "calchep"
    target = options.outliers if calc else options.report
    if target is None or not 1 <= options.workers <= options.points // 10000:
        parser.error("Select the backend's output file and at least 10,000 points per worker")
    root = Path(tempfile.mkdtemp(prefix=options.backend + "-ranges-", dir=target.parent))
    output_flag = "--outliers" if calc else "--report"
    executable = str(options.executable.resolve())
    def command(count, dest):
        return [executable, "--points", str(count), "--seed", str(options.seed), output_flag, str(dest)]
    def run(i):
        begin = i * options.points // options.workers
        count = (i + 1) * options.points // options.workers - begin
        log = root / f"{begin}.log"
        part = root / (str(begin) + target.suffix)
        with log.open("w") as out:
            status = subprocess.run(command(count, part) + ["--point-offset", str(begin)],
                                    stdout=out, stderr=subprocess.STDOUT).returncode
        return status, count, log, part
    print(f"Comparing {options.points} points in {options.workers} contiguous ranges, seed {options.seed}.", flush=True)
    with ThreadPoolExecutor(max_workers=options.workers) as pool:
        ranges = list(pool.map(run, range(options.workers)))
    diagnostic = False
    failed_range = False
    for status, count, log, part in ranges:
        if calc:
            if status == 3 and "Amplitude validation: FAIL" in log.read_text().splitlines():
                diagnostic = True
            elif status:
                raise RuntimeError(f"CalcHEP exited {status}. See {log}")
            else:
                read_calchep(log, count, options.seed)
        else:
            report = json.loads(part.read_text())
            if status == 1 and report["Status"] == "FAIL":
                failed_range = diagnostic = True
            elif status or report["Status"] != "PASS" or report["Passed"] is not True:
                raise RuntimeError(f"MadGraph range did not pass. See {log} and {part}")
            elif "NativePrecisionComparison" in report:
                diagnostic = True
    if diagnostic:
        # Keep raw shard results. Repeat the full sample for the ordinary
        # diagnostic and precision reports, preserving the original numbering.
        print(f"Repeating the full sample for diagnostics. Original ranges: {root}", flush=True)
        status = subprocess.run(command(options.points, target)).returncode
        if calc and status in (0, 3):
            def outlier_ids(file):
                with file.open(newline="") as stream:
                    return {int(row["point"]) for row in csv.DictReader(stream)}
            expected = set().union(*(outlier_ids(part) for _, _, _, part in ranges))
            if not expected or status != 3 or expected != outlier_ids(target):
                raise RuntimeError(f"Serial and parallel CalcHEP outliers differ. See {root}")
        if not calc and status == 0:
            full = json.loads(target.read_text(), parse_float=Decimal)
            if failed_range or "NativePrecisionComparison" not in full:
                shutil.copy2(target, root / "serial-comparison.json")
                full.update(Passed=False, Status="ERROR", Message=f"Serial and parallel precision outcomes differ. See {root}")
                target.write_text(report_json(full) + "\n")
                raise RuntimeError(full["Message"])
        return status
    if calc:
        maxima = []
        header = None
        for _, count, log, part in ranges:
            maxima.append(read_calchep(log, count, options.seed))
            with part.open(newline="") as f:
                rows = csv.reader(f)
                names = next(rows)
                if names[:3] != ["point", "hepcat", "calchep"] or (header and names != header) or next(rows, None) is not None:
                    raise ValueError(f"Unexpected CalcHEP outlier data in {part}")
                header = names
        with target.open("w", newline="") as out:
            csv.writer(out, lineterminator="\n").writerow(header)
        n = options.points
        print(f"Amplitude validation: PASS\nSeed: {options.seed}\nPoints requested/generated/compared: {n}/{n}/{n}")
        print(f"Mismatches/errors: 0/0\nMaximum relative/absolute error: "
              f"{max(r for r, a in maxima)}/{max(a for r, a in maxima)}")
        print("Every requested common phase-space point agrees.")
    else:
        merge_madgraph([part for _, _, _, part in ranges], [n for _, n, _, _ in ranges],
                       options.points, options.seed, target)
    shutil.rmtree(root)
    return 0


if __name__ == "__main__":
    sys.exit(main())
