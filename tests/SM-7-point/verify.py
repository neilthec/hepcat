"""Check one seven-point family from construct.cpp, including split signed runs.

Pass the data directories themselves. For a combined run give the same
directory to --signed and --mg. This audit needs no generated build tree.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import runpy
import shlex


ROOT = Path(__file__).resolve().parents[2]
SIX = ROOT / "tests/SM-6-point"
physical = runpy.run_path(str(SIX / "physical-external.py"))
seed_catalog = runpy.run_path(str(SIX / "sewing_seeds.py"))
four_point = seed_catalog["FOUR_POINT_INPUTS"]
legacy_four_point = seed_catalog["LEGACY_FOUR_POINT_INPUTS"]


def members(legs, *, leg_count=7):
    """The driver numbers the first vector with the low bit. Join by signs."""
    if leg_count not in (7, 8, 9) or len(legs) != leg_count:
        raise ValueError(f"Expected {leg_count} all-incoming particle names")
    if any(name.endswith((".+", ".-")) for name in legs):
        raise ValueError("Give the whole family with unlabeled photons and gluons")
    vectors = [i for i, name in enumerate(legs) if name in ("A", "G")]
    result = {}
    for index in range(1 << len(vectors)):
        names = list(legs)
        signs = ""
        for j, pos in enumerate(vectors):
            signs += "-" if index & (1 << j) else "+"
            names[pos] += "." + signs[-1]
        result[signs or "none"] = names
    return result


def table(path, expected):
    rows = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            h = row["helicity"]
            if h in rows or h not in expected or int(row["state"]) != expected[h]:
                raise ValueError(f"Duplicate or incorrect helicity {h} in {path}")
            rows[h] = row
    if not rows:
        raise ValueError(f"Empty table {path}")
    return rows


def graph(path, legs, size):
    """Hash the archive in blocks since large graphs can exceed laptop RAM."""
    digest = hashlib.sha256()
    with path.open("rb") as source:
        header = [source.readline() for _ in range(2 + len(legs))]
        count, nodes = map(int, header[1].split())
        if (header[0] != b"HEPCAT-EXPRESSION-GRAPH 1\n" or count != len(legs) or nodes < 1
                or any(not line.startswith(f'"{leg}" "'.encode()) for line, leg in zip(header[2:], legs))):
            raise ValueError(f"Unexpected graph or external particles in {path}")
        digest.update(b"".join(header))
        lines = 0
        zero = False
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
            lines += block.count(b"\n")
            zero = nodes == 1 and block == b'0 "0" 0\n'
        if source.tell() != size or lines != nodes:
            raise ValueError(f"Incomplete graph {path}")
    return digest.hexdigest(), zero


def construction(directory, family, indices, inputs, statuses):
    status = (directory / "status").read_text().strip()
    if status not in statuses:
        raise ValueError(f"Unfinished run in {directory} ({status})")
    if json.loads((directory / "sewing-inputs.json").read_bytes()) != inputs:
        raise ValueError(f"Different sewing inputs in {directory}")
    rows = table(directory / "construction.tsv", indices)
    graphs = {}
    for h, row in rows.items():
        if row["legs"].split(",") != family[h]:
            raise ValueError(f"Different legs for {h} in {directory}")
        path = directory / "expressions" / f"{indices[h]}.expr"
        graphs[h] = graph(path, family[h], int(row["bytes"]))
    return graphs


def signed_check(row, points, seed, zero):
    errors = [float(row[k]) for k in ("max_absolute", "max_relative",
                                     "replay_max_absolute", "replay_max_relative")]
    replays = int(row["replays"])
    if (row["status"] != "PASS" or row["failure_seed"] or int(row["failures"])
            or int(row["seed"]) != seed or int(row["requested"]) != points
            or int(row["compared"]) != points or not 0 <= replays <= int(row["nonzero"]) <= points
            or (not zero and int(row["nonzero"]) == 0)
            or not all(math.isfinite(v) and v >= 0 for v in errors)
            or bool(replays) != bool(row["outlier_seed"])
            or (replays and not row["outlier_seed"].isdigit())
            or (not replays and (errors[1] > 1e-8 or errors[2] or errors[3]))
            or (not zero and errors[3] > 1e-8)):
        raise ValueError(f"Invalid signed comparison for {row['helicity']}: {row}")
    # Only a literal zero can use the signed validator's bound on roundoff
    # in the independent sum of diagrams at the replayed point.
    return replays, errors[1], errors[3]


def madgraph_check(mg, family, points, seed, *, graphs=None):
    n = len(next(iter(family.values())))
    if (mg / "ranges").is_dir():
        return _madgraph_ranges(mg, family, points, seed, graphs, n)
    exits = (mg / "engine-exits.tsv").read_text().splitlines()
    if exits != ["configuration\tcalchep\tmadgraph", "0\tSKIPPED\t0"]:
        raise ValueError("Incomplete MadGraph run")
    count = physical["verify"]["verify_madgraph"](mg, points, seed, n)
    return _madgraph_report(mg, family, points, graphs, n, count)


def _madgraph_ranges(mg, family, points, seed, graphs, n):
    """Check each invocation against its offset, frozen graphs and executable."""
    if graphs is None or (mg / "madgraph-comparison.json").exists():
        raise ValueError("Need frozen graphs and unambiguous range reports")
    hashes = {f"expressions/{i}.expr": graphs[h][0] for i, h in enumerate(family)}
    launch = set()
    config = (mg / "madevent-config.json").read_bytes()
    ranges = []
    for d in (mg / "ranges").iterdir():
        with (d / "range.tsv").open() as stream:
            row, = csv.DictReader(stream, delimiter="\t")
        offset, size = int(row["offset"]), int(row["points"])
        command = shlex.split((d / "command").read_text())
        if (int(row["seed"]) != seed or size < 10000 or
                command[1:7] != ["--points", str(size), "--point-offset", str(offset), "--seed", str(seed)]
                or len(command) != 11 or command[7] != "--workers" or int(command[8]) <= 0
                or command[9] != "--report" or Path(command[10]).name != "madgraph-comparison.json"
                or (d / "run-exit.tsv").read_text().splitlines() != ["madgraph", "0"]):
            raise ValueError("Invalid MadGraph range command or exit status")
        files = [line.split(maxsplit=1) for line in (d / "graphs.sha256").read_text().splitlines()]
        if (len(files) != len(hashes) or {name: sha for sha, name in files} != hashes
                or (d / "madevent-config.json").read_bytes() != config):
            raise ValueError("Different graphs or configuration in a MadGraph range")
        drivers = (d / "drivers.sha").read_text().splitlines()
        if not drivers or drivers[-1].split(maxsplit=1)[1] != command[0]:
            raise ValueError("Missing MadGraph range executable")
        launch.add((row["source"], tuple(drivers)))
        ranges.append((d, offset, size))
    if len(launch) != 1:
        raise ValueError("Expected one build for all MadGraph ranges")
    ranges.sort(key=lambda entry: entry[1])
    count = physical["verify"]["verify_madgraph_ranges"](ranges, points, seed, n)
    checks = [_madgraph_report(d, family, size, graphs, n, count) for d, _, size in ranges]
    result = dict(checks[0], ranges=len(ranges))
    for key in ("madgraph_max_relative", "madgraph_max_zero_absolute"):
        result[key] = max((r[key] for r in checks if r[key] is not None), default=None)
    for key in ("madgraph_comparisons", "matched_points"):
        result[key] = sum(r[key] for r in checks)
    result["precision_replay"] = any(r["precision_replay"] for r in checks)
    return result


def _madgraph_report(mg, family, points, graphs, n, count):
    pdgs, spins, massless, states = physical["external_states"](ROOT / "models/prtcls1.mdl", family, n)
    config = json.loads((mg / "madevent-config.json").read_bytes())
    report = json.loads((mg / "madgraph-comparison.json").read_bytes())
    reference = json.loads(report["ReferenceBuildJSON"])
    if (count != len(states) or len(config["HelicityConfigurations"]) != count
            or set(map(tuple, config["HelicityConfigurations"])) != states
            or config["Spin2"] != spins or config["LegOrder"] != list(range(1, n + 1))
            or [m == 0 for m in config["Masses"]] != massless
            or type(config["FixedHelicitySpinSum"]) is not bool):
        raise ValueError("Different SPINAS spin states or external legs")
    if (reference["Status"] != "READY" or reference["ExternalCount"] != n
            or reference["ExcludedParticles"] or reference["MadGraphRestriction"]
            or len(reference["Masses"]) != n
            or any(not math.isfinite(a) or a < 0 or not math.isclose(a, b, rel_tol=2e-10)
                   for a, b in zip(config["Masses"], reference["Masses"]))):
        raise ValueError("MadGraph restrictions or external masses differ")
    for model in (config, reference):
        if (model["AllowedParticlePDGs"] or model["PhysicalPDGs"] != pdgs
                or model["ParameterRules"]["lamWS"] != 0
                or Path(model["MadGraphModel"]).parts[-3:] != ("reference-models", "madgraph", "sm")):
            raise ValueError("Unexpected MadGraph crossing, species restriction or model")
    if (reference["PreservedWidths"] or not reference["ZeroedWidths"]
            or any(item["Value"] != 0 or reference["ParameterRules"].get(item["Name"], 0) != 0
                   for item in reference["ZeroedWidths"])):
        raise ValueError("Expected zero widths for MadGraph validation")
    relative, absolute = [], []
    for row in report["Rows"]:
        if row["ExpectedExactZero"] is True:
            # An absolute bound is meaningful only for the corresponding
            # zero amplitude. A zero sum requires every helicity to vanish.
            if graphs is not None:
                signs = "".join("+" if h > 0 else "-" for h, s, m in
                                zip(row["Helicities"], spins, massless) if s == 2 and m)
                labels = family if row["Kind"] == "PolarizationSum" else [signs or "none"]
                if not all(graphs[h][1] for h in labels):
                    raise ValueError("MadGraph zero exemption lacks a zero frozen graph")
            if not row["MaximumAbsoluteError"] <= row["ZeroAbsoluteTolerance"] <= 1e-22:
                raise ValueError("Exact-zero MadGraph residual exceeds tolerance")
            absolute.append(row["MaximumAbsoluteError"])
        elif row["ExpectedExactZero"] is not False or row["MaximumRelativeError"] > 1e-7:
            raise ValueError("MadGraph relative residual exceeds tolerance")
        else:
            relative.append(row["MaximumRelativeError"])
    return dict(madgraph_rows=count + 1, madgraph_comparisons=(count + 1) * points,
                madgraph_max_relative=max(relative, default=None),
                madgraph_max_zero_absolute=max(absolute, default=None),
                fixed_spin_sum=config["FixedHelicitySpinSum"],
                precision_replay="NativePrecisionComparison" in report,
                matched_points=len(report.get("MatchedBinary128", [])))


def verify(signed: list[Path], mg: Path, legs: list[str], points: int, seed: int,
           *, signed_points=None, signed_seed=None, leg_count=7):
    signed_points = points if signed_points is None else signed_points
    signed_seed = seed if signed_seed is None else signed_seed
    if points < 10000 or signed_points < 1 or min(seed, signed_seed) < 0:
        raise ValueError(f"Invalid {leg_count}-point sample count or seed")
    family = members(legs, leg_count=leg_count)
    indices = {h: i for i, h in enumerate(family)}
    inputs = json.loads((mg / "sewing-inputs.json").read_bytes())
    rows = inputs["inputs"]
    # A new run reads only model 1. Archive both paired workflows
    # separately and require identical signed and MadGraph manifests.
    schema = inputs["schema"]
    if leg_count == 9 and schema != 3:
        raise ValueError("Nine-point checks require elementary sewing inputs")
    if schema == 3:
        primary = [r["legs"] for r in rows["amps1.mdl"]]
        cubics = [tuple(sorted(p)) for p in primary if len(p) == 3]
        if (set(rows) != {"amps1.mdl"} or len(cubics) != 71 or len(set(cubics)) != 71
                or [p for p in primary if len(p) != 3] != [["h"] * 4]):
            raise ValueError("Invalid elementary sewing inputs")
    else:
        expected = {1: legacy_four_point, 2: four_point}.get(schema)
        if (expected is None or set(rows) != {"amps1.mdl", "amps2.mdl"}
                or len(rows["amps1.mdl"]) != 71 or any(len(r["legs"]) != 3 for r in rows["amps1.mdl"])
                or sorted(sorted(r["legs"]) for r in rows["amps2.mdl"]) != sorted(map(sorted, expected))):
            raise ValueError("Invalid restricted sewing inputs for this schema")
    graphs = construction(mg, family, indices, inputs, {"MG_PASS", "PASS"})
    if graphs.keys() != family.keys():
        raise ValueError("Missing MadGraph construction states")
    checked = {}
    for path in signed:
        # The numerical gluon validator operates directly on the MG export's
        # frozen graphs. It never changes the original export's status file.
        shared = path == mg and (mg / "status").read_text().strip() == "MG_PASS"
        if shared and list(legs) != ["G"] * leg_count:
            raise ValueError("Expected a separate signed run for this family")
        frozen = graphs if path == mg else construction(path, family, indices, inputs, {"SIGNED_PASS", "PASS"})
        rows = table(path / "signed.tsv", indices)
        if shared and any(row["detail"] != "Frozen graph vs numerical CalcHEP rule contractions"
                          for row in rows.values()):
            raise ValueError("Missing gluon reference check")
        if rows.keys() != frozen.keys() or checked.keys() & rows.keys():
            raise ValueError(f"Missing or duplicate signed states in {path}")
        for h, row in rows.items():
            if frozen[h] != graphs[h]:
                raise ValueError(f"Different signed and MadGraph graphs for {h} in {path}")
            checked[h] = signed_check(row, signed_points, signed_seed, graphs[h][1])
    if checked.keys() != family.keys():
        raise ValueError(f"Missing signed states {sorted(family.keys() - checked.keys())}")
    external = madgraph_check(mg, family, points, seed, graphs=graphs)
    return dict(status="PASS", legs=legs, states=len(family), points=points, seed=seed,
                signed_points=signed_points, signed_seed=signed_seed,
                signed_comparisons=len(family) * signed_points,
                signed_replays=sum(v[0] for v in checked.values()),
                signed_max_relative=max(v[1] for v in checked.values()),
                signed_replay_max_relative=max(v[2] for v in checked.values()),
                graphs={h: graphs[h][0] for h in family}, **external)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--signed", type=Path, nargs="+", required=True)
    parser.add_argument("--mg", type=Path, required=True)
    parser.add_argument("--legs", nargs=7, required=True)
    parser.add_argument("--points", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--signed-points", type=int)
    parser.add_argument("--signed-seed", type=int)
    print(json.dumps(verify(**vars(parser.parse_args())), allow_nan=False))
