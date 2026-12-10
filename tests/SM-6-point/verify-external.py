"""Verify completed reference comparisons before accepting or resuming a six-point family."""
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
    if not previous["precision_pass"](replay, len(captured), seed, directory):
        raise ValueError("CalcHEP precision replay is incomplete")
    return "PRECISION_REPLAY_PASS"


def verify_madgraph(directory, points, seed, leg_count=6):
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
    return len(expected)


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5):
        sys.exit("Usage: verify-external.py EXTERNAL_DIR POINTS SEED [LEG_COUNT]")
    directory, points, seed = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    leg_count = int(sys.argv[4]) if len(sys.argv) == 5 else 6
    if leg_count not in (4, 5, 6):
        sys.exit("Expected four to six external legs")
    if (directory / "engine-exits.tsv").read_text().splitlines() != [
            "configuration\tcalchep\tmadgraph", "0\t0\t0"]:
        sys.exit("Incomplete external validation")
    calchep = verify_calchep(directory, points, seed)
    helicities = verify_madgraph(directory, points, seed, leg_count)
    print(f"CalcHEP {calchep}, polarization sum at {points} points")
    print(f"MadGraph PASS, {helicities} fixed-helicity comparisons and polarization sum at {points} points each")
    print(f"Seed {seed}")
