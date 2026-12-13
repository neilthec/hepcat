"""Verify completed reference comparisons before accepting or resuming a family."""
import argparse
import csv
import itertools
import json
import math
import re
import runpy
import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parents[1]


def verify_calchep(directory, points, seed):
    log = directory / "calchep-comparison.log"
    lines = log.read_text().splitlines()
    counts = f"Points requested/generated/compared: {points}/{points}/{points}"
    if counts not in lines or f"Seed: {seed}" not in lines:
        raise ValueError("CalcHEP seed or point count differs")
    if "Amplitude validation: PASS" in lines:
        parser = runpy.run_path(str(TESTS.parent / "csource/external_templates/validation-workers.py"))
        parser["read_calchep"](log, points, seed)
        return "PASS"
    mismatch, = [re.fullmatch(r"Mismatches/errors: (\d+)/0", line) for line in lines
                 if line.startswith("Mismatches/errors:")]
    if (not mismatch or "Amplitude validation: FAIL" not in lines
            or "CalcHEP binary128 replay of every saved raw outlier: PASS" not in lines):
        raise ValueError("CalcHEP has unresolved mismatches or evaluation errors")
    with (directory / "calchep-outliers.csv").open(newline="") as source:
        captured = [int(row["point"]) for row in csv.DictReader(source)]
    if (len(captured) != int(mismatch[1]) or len(set(captured)) != len(captured)
            or any(not 1 <= index <= points for index in captured)):
        raise ValueError("CalcHEP raw outlier sample is incomplete")
    replay = json.loads((directory / "calchep-precision.json").read_text())
    previous = runpy.run_path(str(TESTS / "SM-5-point/native-progress.py"))
    manifest = "calchep-replay.json"
    if not (replay["ManifestSHA256"] == replay["ExportSourcesSHA256"][manifest]
            == previous["digest"](directory / manifest)):
        raise ValueError("CalcHEP precision replay belongs to another export")
    if not previous["precision_pass"](replay, len(captured), seed, directory):
        raise ValueError("CalcHEP precision replay is incomplete")
    return "PRECISION_REPLAY_PASS"


def verify_matched_replay(report, points, seed, *, point_offset=0):
    """Verify the remaining row/point discrepancies at shared on-shell momenta."""
    required = {"MatchedBinary128", "ChartMismatchPoints", "ReferenceChartComparison", "SPINASPrecisionBuildJSON"}
    if required.isdisjoint(report):
        return
    if not required.issubset(report):
        raise ValueError("Incomplete matched replay evidence")
    old = report["ReferenceChartComparison"]
    build = json.loads(report["SPINASPrecisionBuildJSON"])
    reference = json.loads(report["PrecisionBuildJSON"])
    for info in (build, reference):
        if info["Status"] != "READY" or info["MantissaBits"] != 113:
            raise ValueError("Missing binary128 build")
    if (not re.fullmatch("[0-9a-f]{64}", build["InputSourcesSHA256"]["process.cpp"])
            or not reference["MatrixAndArchiveSourcesSHA256"]
            or not 0 <= report["MaximumChartComponentChangeOverBeamEnergy"] <= 16 * sys.float_info.epsilon):
        raise ValueError("Invalid precision sources or excessive momentum correction")
    if (old["Status"] != "FAIL" or old["Seed"] != seed or len(old["Rows"]) != len(report["Rows"])
            or any(not report.get(name) or report[name]["Seed"] != seed
                   for name in ("NativePrecisionComparison", "UnprojectedBinary128Comparison"))):
        raise ValueError("Missing original MadGraph comparison")

    replays = {}
    for item in report["MatchedBinary128"]:
        row, point = item["RowIndex"], item["Point"]
        if (type(row) is not int or type(point) is not int or not 0 <= row < len(old["Rows"])
                or not point_offset < point <= point_offset + points or (row, point) in replays):
            raise ValueError("Invalid or duplicate matched row and point")
        original, value, target = (item[k] for k in ("OriginalHEPCATValue", "HEPCATValue", "MadGraphValue"))
        if (not all(math.isfinite(v) and v >= 0 for v in (original, value, target))
                or abs(original-target) <= 1e-7 * max(original, target)
                or abs(value-target) > 1e-7 * max(value, target)):
            raise ValueError("Invalid or unresolved matched residual")
        replays[row, point] = item
    inventory = report["ChartMismatchPoints"]
    if (not replays or len(inventory) != len(old["Rows"])
            or any(type(p) is not int for row in inventory for p in row)
            or sum(map(len, inventory)) != len(replays)
            or {(i, p) for i, row in enumerate(inventory) for p in row} != set(replays)):
        raise ValueError("Matched replay differs from the original chart mismatch points")
    for i, (before, after) in enumerate(zip(old["Rows"], report["Rows"])):
        if after["MaximumRelativeError"] > 1e-7 and (
                not after["ExpectedExactZero"] or after["ZeroAbsoluteTolerance"] > 1e-22
                or after["MaximumAbsoluteError"] > 1e-22):
            raise ValueError("Matched replay exceeded the campaign tolerance")
        if before["Passed"]:
            if before != after or any(k == i for k, _ in replays):
                raise ValueError("A previously passing helicity changed")
            continue
        if (before["Status"] != "FAIL" or before["ExpectedExactZero"] or before["EvaluationErrors"]
                or any(before[k] != after[k] for k in ("Kind", "Helicities", "ExpectedExactZero",
                                                       "RequestedPoints", "GeneratedPoints", "ComparedPoints"))
                or before["Mismatches"] != sum(k == i for k, _ in replays)):
            raise ValueError("Incomplete matched replay coverage")
        first = before["FirstFailure"]
        match = replays.get((i, first["Point"]))
        if (not match or first["HEPCATValue"] != match["OriginalHEPCATValue"]
                or first["MadGraphValue"] != match["MadGraphValue"]):
            raise ValueError("Matched replay lost the original failing point")


def verify_madgraph(directory, points, seed, leg_count=6, *, point_offset=0):
    if type(point_offset) is not int or point_offset < 0:
        raise ValueError("Invalid MadGraph point offset")
    config = json.loads((directory / "madevent-config.json").read_text())
    report = json.loads((directory / "madgraph-comparison.json").read_text())
    if "MadGraph helicity validation: PASS" not in (directory / "madgraph-comparison.log").read_text().splitlines():
        raise ValueError("MadGraph did not finish")
    if report["Passed"] is not True or report["Status"] != "PASS" or report["Seed"] != seed:
        raise ValueError("MadGraph comparison failed or used a different seed")
    expected = set(map(tuple, config["HelicityConfigurations"]))
    if (len(config["Spin2"]) != leg_count or len(config["Masses"]) != leg_count
            or any(len(h) != leg_count for h in expected)):
        raise ValueError(f"Invalid {leg_count}-leg reference configuration")
    indices = [i for i, (spin, mass) in enumerate(zip(config["Spin2"], config["Masses"]))
               if spin == 2 and mass == 0]
    projections = {tuple(h[i] for i in indices) for h in expected}
    if (projections != set(itertools.product((-2, 2), repeat=len(indices)))
            or len(expected) != len(projections)):
        raise ValueError(f"Reference configuration is missing a {leg_count}-leg helicity assignment")
    required = {("FixedHelicity", h) for h in expected} | {("PolarizationSum", ())}
    rows = report["Rows"]
    if len(rows) != len(required) or {(r["Kind"], tuple(r["Helicities"])) for r in rows} != required:
        raise ValueError("Incomplete or duplicated MadGraph helicity rows")
    for row in rows:
        if (row["Passed"] is not True or row["Status"] != "PASS" or row["FirstFailure"] is not None
                or row["Mismatches"] or row["EvaluationErrors"]
                or any(row[k] != points for k in ("Points", "RequestedPoints", "GeneratedPoints", "ComparedPoints"))
                or any(not math.isfinite(row[k]) or row[k] < 0 for k in ("MaximumRelativeError", "MaximumAbsoluteError"))):
            raise ValueError(f"Incomplete MadGraph {row['Kind']} row for {row['Helicities']}")
    verify_matched_replay(report, points, seed, point_offset=point_offset)
    return len(expected)


def verify_madgraph_ranges(ranges, points, seed, leg_count=6):
    """Check disjoint runs of one exported process, keeping all precision reports.

    Each entry gives a report directory, the zero-based --point-offset and
    the --points count from its run receipt. The validator numbers outliers
    from one in the original seeded sample, even in later ranges.
    """
    next_offset = 0
    configuration = None
    reports = set()
    for directory, offset, count in ranges:
        if (type(offset) is not int or type(count) is not int or offset != next_offset
                or count <= 0 or offset + count > points):
            raise ValueError("Missing or overlapping MadGraph range")
        path = directory / "madgraph-comparison.json"
        stat = path.stat()
        identity = (stat.st_dev, stat.st_ino)
        if identity in reports:
            raise ValueError("Reused MadGraph range report")
        reports.add(identity)
        current = json.loads((directory / "madevent-config.json").read_bytes())
        if configuration is None:
            configuration = current
        elif configuration != current:
            raise ValueError("MadGraph ranges use different process configurations")
        helicities = verify_madgraph(directory, count, seed, leg_count, point_offset=offset)
        next_offset += count
    if not reports or next_offset != points:
        raise ValueError("Incomplete MadGraph range coverage")
    return helicities


def verify_external(directory, points, seed, leg_count=6, with_calchep=False):
    # A skipped engine is explicit. Older combined receipts still need both
    # reports, and the four- and five-point workflows always run both.
    exits = (directory / "engine-exits.tsv").read_text().splitlines()
    if len(exits) != 2 or exits[0] != "configuration\tcalchep\tmadgraph":
        raise ValueError("Incomplete engine exit record")
    if exits[1] == "0\t0\t0":
        calchep = verify_calchep(directory, points, seed)
    elif exits[1] == "0\tSKIPPED\t0" and leg_count == 6 and not with_calchep:
        calchep = "SKIPPED"
    else:
        raise ValueError("Incomplete external validation")
    helicities = verify_madgraph(directory, points, seed, leg_count)
    return calchep, helicities


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("points", type=int)
    p.add_argument("seed", type=int)
    p.add_argument("leg_count", nargs="?", type=int, choices=(4, 5, 6), default=6)
    p.add_argument("--with-calchep", action="store_true", help="Require a CalcHEP sum also at six points")
    args = p.parse_args()
    calchep, helicities = verify_external(**vars(args))
    if calchep == "SKIPPED":
        print("CalcHEP SKIPPED")
    else:
        print(f"CalcHEP {calchep}, polarization sum at {args.points} points")
    print(f"MadGraph PASS, {helicities} fixed-helicity comparisons and polarization sum at {args.points} points each")
    print(f"Seed {args.seed}")
