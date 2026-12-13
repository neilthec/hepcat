#!/usr/bin/env python3
"""Compare native five-point constructors with signed, independently sampled amplitudes."""
import argparse
import csv
from collections import Counter, defaultdict
import fcntl
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
FIELDS = ("case", "sector", "family", "particles", "method", "status", "points", "seed",
          "complexity", "leaves", "construction_s", "validation_s", "total_s", "peak_MB", "workers", "construction_cpu_s", "validation_cpu_s", "detail")


def inputs(binary, root):
    files = [binary, root / "tests/SM-5-point/inventory.json"]
    for directory, numbers in [(root / "models", (1, 2)), (root / "tests/reference-models/calchep", (1,))]:
        for n in numbers:
            # The native constructors use cuts through four legs. A file
            # ending in ".6.1.mdl" is a six-point part, not model 1.
            files.extend(sorted(directory.glob(f"*[a-z]{n}.mdl")))
            files.extend(sorted(directory.glob(f"amps{n}.[34].*.mdl")))
    return files


def revisions(files):
    result = []
    for path in files:
        info = path.stat()
        result.append((info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns))
    return result


def fingerprint(files):
    stamp = hashlib.sha256()
    for file in files:
        stamp.update(file.name.encode())
        with file.open("rb") as src:
            for chunk in iter(lambda: src.read(1024 * 1024), b""):
                stamp.update(chunk)
    return stamp.hexdigest()


def save_table(path, rows, fields):
    pending = path.with_suffix(".tmp")
    with pending.open("w") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    pending.replace(path)


def save_summary(path, rows):
    sectors = defaultdict(dict)
    for row in rows:
        for sector in ("All sectors", row["sector"]):
            sectors[sector].setdefault(row["case"], {})[row["method"]] = row
    summary = []
    for sector, cases in sectors.items():
        counts = Counter(c["ordered"]["status"] for c in cases.values())
        pairs = [(c["ordered"], c["standard"]) for c in cases.values()
                 if "standard" in c and c["standard"]["status"] == c["ordered"]["status"] == "PASS"]
        timed = [(o, s) for o, s in pairs if o.get("construction_cpu_s", "") != ""
                 and s.get("construction_cpu_s", "") != ""]
        summary.append(dict(sector=sector, cases=len(cases), ordered_pass=counts["PASS"],
                            ordered_fail=counts["FAIL"], ordered_unresolved=counts["UNRESOLVED"],
                            ordered_timeout=counts["TIMEOUT"], ordered_error=counts["ERROR"],
                            ordered_pending=counts["PENDING"], passed_pairs=len(pairs),
                            ordered_simpler=sum(o["complexity"] < s["complexity"] for o, s in pairs),
                            equal_complexity=sum(o["complexity"] == s["complexity"] for o, s in pairs),
                            ordered_larger=sum(o["complexity"] > s["complexity"] for o, s in pairs),
                            timed_pairs=len(timed),
                            ordered_construction_cpu_s=round(sum(o["construction_cpu_s"] for o, _ in timed), 3),
                            standard_construction_cpu_s=round(sum(s["construction_cpu_s"] for _, s in timed), 3)))
    if summary:
        save_table(path, summary, summary[0].keys())


def run_case(row, args, signature, verify_inputs):
    verify_inputs()
    case, method = row["case"], row["method"]
    directory = args.output / case / method
    directory.mkdir(parents=True, exist_ok=True)
    receipt = directory / "result.json"
    if receipt.exists():
        old = json.loads(receipt.read_text())
        passed = old["row"]["status"] == "PASS"
        reuse = ((passed and (directory / "checks.tsv").is_file() and (directory / "amplitude.expr.gz").is_file())
                 or (not passed and args.resume_failures and old.get("timeout") == args.timeout))
        if old["signature"] == signature and reuse:
            return old["row"]
    log = directory / "run.log"
    # Clear products from an older attempt before saving this case's evidence.
    for name in ("checks.tsv", "amplitude.expr.gz"):
        (directory / name).unlink(missing_ok=True)
    try:
        with tempfile.TemporaryDirectory(dir=directory) as tmp:
            cmd = [str(args.binary), "--root", str(args.root), "--case", case, "--native-only",
                   "--workers", str(args.workers), "--points", str(args.points), "--seed", str(args.seed), "--output", tmp]
            if args.force_method:
                cmd.extend(["--method", "ordered" if method == "ordered" else "ordinary"])
            elif method == "ordered":
                cmd.append("--ordered-residues")
            with log.open("w") as stream:
                child = subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, timeout=args.timeout)
            lines = log.read_text()
            check = next(Path(tmp).glob(f"run-*/*/{case}.checks.tsv"), None)
            if check:
                shutil.copyfile(check, directory / "checks.tsv")
            if child.returncode:
                messages = [s.strip() for s in lines.splitlines() if "Unresolved:" in s]
                failed_checks = []
                if check:
                    for fields in csv.reader(check.read_text().splitlines(), delimiter="\t"):
                        if "FAIL" in fields[1:3]:
                            failed_checks.append(fields[0])
                if failed_checks:
                    row.update(status="FAIL", detail="Failed checks: " + ", ".join(failed_checks))
                else:
                    row.update(status="UNRESOLVED", detail=messages[-1] if messages else f"driver exit {child.returncode}")
            else:
                counts = re.search(r"Complexity (\d+), (\d+) leaves, ([\d.]+) s total", lines)
                stages = dict(re.findall(r"^      (.+?)  +([\d.]+) s$", lines, re.M))
                if not check or not any(line.startswith(f"Feynman\tPASS\t{args.points}\t0\t")
                                        for line in check.read_text().splitlines()):
                    raise ValueError("missing signed Feynman pass or incorrect point count")
                if method == "ordered" and "Factorization: OrderedTransverseResidues" not in lines:
                    raise ValueError("unexpected construction route")
                if args.force_method:
                    expected = "ordinary" if method == "standard" else "ordered"
                    if (f"First method  {expected} (forced by caller)" not in lines or
                            f"Final method  {expected}\n" not in lines or "Tried both methods" in lines):
                        raise ValueError("benchmark did not use the requested method exclusively")
                with (check.parent / (case + ".expr")).open("rb") as src, gzip.open(directory / "amplitude.expr.gz", "wb") as dst:
                    shutil.copyfileobj(src, dst)
                cpu = re.search(r"CPU seconds \(construction, validation\)\s+([\d.]+), ([\d.]+)", lines)
                if cpu:
                    row.update(construction_cpu_s=float(cpu[1]), validation_cpu_s=float(cpu[2]))
                peak = re.search(r"Process peak memory\s+([\d.]+) MB", lines)
                row.update(status="PASS", complexity=int(counts[1]), leaves=int(counts[2]), total_s=float(counts[3]),
                           validation_s=float(stages.pop("Validate")), peak_MB=float(peak[1]) if peak else "",
                           construction_s=round(sum(map(float, stages.values())), 2))
    except subprocess.TimeoutExpired:
        stage = "validation" if "    Validate\n" in log.read_text() else "construction"
        row.update(status="TIMEOUT", detail=f"{args.timeout} s limit reached during {stage}")
    except (OSError, ValueError, AttributeError, KeyError, TypeError) as error:
        row.update(status="ERROR", detail=str(error))
    verify_inputs()
    pending = receipt.with_suffix(".tmp")
    pending.write_text(json.dumps({"signature": signature, "timeout": args.timeout, "row": row}, indent=2) + "\n")
    pending.replace(receipt)
    return row


def inventory(args):
    data = json.loads((args.root / "tests/SM-5-point/inventory.json").read_text())
    families = {f["ID"]: f["ExportName"] for f in data["Families"]}
    groups = {}
    for case in data["Cases"]:
        if args.case and case["ID"] not in args.case:
            continue
        if args.representatives and not case["IsRepresentative"]:
            continue
        groups.setdefault(case["Sector"], []).append(case)
    if args.case and set(args.case) != {c["ID"] for group in groups.values() for c in group}:
        raise ValueError("unrecognized or unselected case")
    for group in groups.values():
        group.sort(key=lambda c: not c["IsRepresentative"])
    methods = ("ordered", "standard") if args.method == "both" else (args.method,)
    rows = []
    cases = [c for block in itertools.zip_longest(*groups.values()) for c in block if c]
    if args.case_file:
        order = {case: i for i, case in enumerate(args.case)}
        cases.sort(key=lambda c: order[c["ID"]])
    for c in cases:
        for method in methods:
            row = dict.fromkeys(FIELDS, "")
            row.update(case=c["ID"], sector=c["Sector"], family=families[c["FamilyID"]],
                       particles=",".join(c["Particles"]), method=method, status="PENDING",
                       points=args.points, seed=args.seed, workers=args.workers)
            rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--points", type=int, default=100000)
    parser.add_argument("--seed", type=int, default=85891)
    parser.add_argument("--workers", type=int, default=1, help="Workers per constructor and validation, one case at a time")
    parser.add_argument("--timeout", type=int, help="Time limit in seconds per case and method")
    parser.add_argument("--method", choices=("ordered", "standard", "both"), default="both")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--case", action="append", default=[])
    selection.add_argument("--case-file", type=Path, help="Run case IDs in the listed order, one per line")
    parser.add_argument("--representatives", action="store_true")
    parser.add_argument("--resume-failures", action="store_true", help="Reuse non-passes at the same time limit")
    args = parser.parse_args()
    if args.case_file:
        args.case = args.case_file.read_text().split()
        if not args.case or len(set(args.case)) != len(args.case):
            parser.error("the case file must contain a nonempty list of distinct case IDs")
    args.root, args.binary, args.output = (path.resolve() for path in (args.root, args.binary, args.output))
    if args.workers < 1 or args.points < 10000 or args.seed <= 0 or (args.timeout is not None and args.timeout <= 0):
        parser.error("use at least 10,000 points, a positive seed and positive worker and time limits")
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / ".lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.error("another comparison is writing this directory")
        files = inputs(args.binary, args.root)
        initial = revisions(files)

        def verify_inputs():
            if revisions(files) != initial:
                raise SystemExit("The executable, inventory or models changed. Restart with the intended build.")

        signature = [fingerprint(files), args.points, args.seed, args.workers]
        verify_inputs()
        # Older laptop sweeps use pinned executables from before automatic routing.
        help_text = subprocess.check_output([str(args.binary), "--help"], text=True)
        args.force_method = "--method auto|ordinary|ordered" in help_text
        rows = inventory(args)
        manifest = args.output / "selection.json"
        selection = [[r["case"], r["method"]] for r in rows]
        if manifest.exists() and json.loads(manifest.read_text()) != selection:
            parser.error("use a separate output directory for a different selection")
        manifest.write_text(json.dumps(selection) + "\n")
        table = args.output / "comparison.tsv"
        save_table(table, rows, FIELDS)
        for i, row in enumerate(rows, 1):
            rows[i-1] = run_case(row, args, signature, verify_inputs)
            save_table(table, rows, FIELDS)
            if args.method != "standard":
                save_summary(args.output / "summary.tsv", rows)
            result = rows[i-1]
            print(f'{i}/{len(rows)} {result["family"]} {result["case"]} {result["method"]} '
                  f'{result["status"]} {result["total_s"]}', flush=True)


if __name__ == "__main__":
    main()
