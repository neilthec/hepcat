"""Audit one fresh SM validation of the physical five- or six-point export.

Use after hepcat-sm-six-validate with the same checkout, manifest, family,
native directory, output directory, seed and leg count. The validator tests
the signed graphs with the optimized exporter. This audit checks the actual
reference setup and returns a JSON summary without changing the reports.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
campaign = runpy.run_path(str(HERE / "campaign.py"))
verify = runpy.run_path(str(HERE / "verify-external.py"))
POINTS = 100000


def read_family(manifest, family):
    members = {}
    with manifest.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["family"] == family:
                if row["helicity"] in members:
                    raise ValueError(f"Repeated helicity for {family}")
                members[row["helicity"]] = row["legs"].split(",")
    if not members:
        raise ValueError(f"Unknown family {family}")
    return members


def external_states(table, members, leg_count):
    """Cross all but the first two legs, keeping chiral neutrinos explicit."""
    particles = {}
    for line in table.read_text().splitlines():
        fields = [item.strip() for item in line.split("|")]
        if len(fields) < 9 or not fields[4].isdigit():
            continue
        name, anti, pdg, spin, mass, _, _, chirality = fields[1:9]
        neutral = name.split(".")[0] == anti.split(".")[0]
        for tag in {name, anti}:
            sign = 1 if neutral or tag == name else -1
            particles[tag] = int(pdg) * sign, int(spin), mass == "0", neutral, chirality

    expected, helicities = None, set()
    for label, legs in members.items():
        pdgs, spins, massless, state = [], [], [], []
        signs = ""
        for index, tag in enumerate(legs):
            pdg, spin, zero, neutral, chirality = particles[tag]
            crossed = index >= 2 and not neutral
            pdgs.append(-pdg if crossed else pdg)
            spins.append(spin)
            massless.append(zero)
            if zero and spin == 2 and tag.endswith((".+", ".-")):
                signs += tag[-1]
                state.append(2 if tag[-1] == "+" else -2)
            elif zero and spin == 1 and chirality in ("L", "R"):
                state.append(-1 if (pdgs[-1] > 0) == (chirality == "L") else 1)
            elif zero and spin:
                raise ValueError(f"Unresolved massless spin on {tag}")
            else:
                state.append(0)
        if len(legs) != leg_count or label != (signs or "none"):
            raise ValueError(f"Invalid assignment {label} for {legs}")
        if expected is None:
            expected = pdgs, spins, massless
        if expected != (pdgs, spins, massless) or tuple(state) in helicities:
            raise ValueError("Mixed processes or duplicate states in family")
        helicities.add(tuple(state))
    if not expected or len(helicities) != 2 ** sum(s == 2 and m for s, m in zip(spins, massless)):
        raise ValueError("Incomplete helicity inventory")
    return (*expected, helicities)


def audit(root, family, members, native, out, seed, leg_count):
    """Bind complete comparison evidence to the submitted external states."""
    root, native, out = map(Path, (root, native, out))
    if leg_count not in (5, 6) or (out / "status").read_text().strip() != "EXTERNAL_PASS":
        raise ValueError(f"Missing completed five- or six-point run for {family}")
    pdgs, spins, massless, states = external_states(root / "models/prtcls1.mdl", members, leg_count)
    for label, legs in members.items():
        receipt = native / label
        if not campaign["native_pass"](receipt, legs, POINTS):
            raise ValueError(f"Missing signed validation for {family} {label}")
        poles = (receipt / "physical-poles.txt").read_text().splitlines()
        checks = {r[0] for r in csv.reader((receipt / "validation.txt").read_text().splitlines(),
                                         delimiter="\t") if len(r) >= 3 and r[2] == "PASS"}
        if (poles[:2] != ["Nonphysical denominators 0", f"Lower multiplicity through {leg_count - 1}"]
                or not {"Reference", "Physical", "Spurious", "HighEnergy"} <= checks):
            raise ValueError(f"Missing physical-only validation for {family} {label}")
    ch, rows = verify["verify_external"](out, POINTS, seed, leg_count)
    if (ch == "SKIPPED") != (leg_count == 6):
        raise ValueError("CalcHEP must run at five points only in this campaign")
    config = json.loads((out / "madevent-config.json").read_bytes())
    report = json.loads((out / "madgraph-comparison.json").read_bytes())
    reference = json.loads(report["ReferenceBuildJSON"])
    if (rows != len(states) or len(config["HelicityConfigurations"]) != rows
            or set(map(tuple, config["HelicityConfigurations"])) != states
            or config["Spin2"] != spins or config["LegOrder"] != list(range(1, leg_count + 1))
            or [m == 0 for m in config["Masses"]] != massless
            or type(config["FixedHelicitySpinSum"]) is not bool):
        raise ValueError("SPINAS export has different external states or missing spin-sum metadata")
    if (reference["Status"] != "READY" or reference["ExternalCount"] != leg_count
            or reference["ExcludedParticles"] or reference["MadGraphRestriction"]
            or len(reference["Masses"]) != leg_count
            or any(not math.isclose(a, b, rel_tol=2e-10)
                   for a, b in zip(config["Masses"], reference["Masses"]))):
        raise ValueError("MadGraph model or external masses differ")
    for model in (config, reference):
        if (model["AllowedParticlePDGs"] or model["PhysicalPDGs"] != pdgs
                or model["ParameterRules"]["lamWS"] != 0
                or Path(model["MadGraphModel"]).parts[-3:] != ("reference-models", "madgraph", "sm")):
            raise ValueError("Unexpected MadGraph crossing, species restriction or model")
    if (reference["PreservedWidths"] or not reference["ZeroedWidths"]
            or any(item["Value"] != 0 or reference["ParameterRules"].get(item["Name"], 0) != 0
                   for item in reference["ZeroedWidths"])):
        raise ValueError("Expected zero widths in MadGraph validation")
    if leg_count == 5:
        calc = json.loads((out / "calchep-replay.json").read_bytes())["CalcHEPValidation"]
        if (calc["Supported"] is not True or calc["Status"] != "AVAILABLE"
                or calc["PhysicalPDGs"] != pdgs or calc["LegOrder"] != config["LegOrder"]
                or calc["AllowedParticlePDGs"] or calc["ModelNumber"] != 1
                or Path(calc["ModelDirectory"]).parts[-2:] != ("reference-models", "calchep")):
            raise ValueError("Unexpected CalcHEP model or external states")
    for row in report["Rows"]:
        if row["ExpectedExactZero"]:
            if not row["MaximumAbsoluteError"] <= row["ZeroAbsoluteTolerance"] <= 1e-22:
                raise ValueError("Exact-zero residual exceeds campaign tolerance")
        elif row["MaximumRelativeError"] > 1e-7:
            raise ValueError("MadGraph relative residual exceeds campaign tolerance")
    return dict(family=family, points=POINTS, seed=seed, helicities=rows,
                calchep=ch, madgraph="PASS", fixed_spin_sum=config["FixedHelicitySpinSum"],
                precision_replay="NativePrecisionComparison" in report,
                matched_points=len(report.get("MatchedBinary128", [])),
                max_relative=max((r["MaximumRelativeError"] for r in report["Rows"]
                                  if not r["ExpectedExactZero"]), default=None),
                max_zero_absolute=max((r["MaximumAbsoluteError"] for r in report["Rows"]
                                       if r["ExpectedExactZero"]), default=None))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("family")
    parser.add_argument("native", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("seed", type=int)
    parser.add_argument("leg_count", type=int, choices=(5, 6))
    args = parser.parse_args()
    result = audit(args.root, args.family, read_family(args.manifest, args.family),
                   args.native, args.out, args.seed, args.leg_count)
    print(json.dumps(result, allow_nan=False))
