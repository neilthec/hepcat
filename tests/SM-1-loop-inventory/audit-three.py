#!/usr/bin/env python3
"""Audit three-point coverage evidence against the model 1 C++ inventory.

From the checkout root, first generate the inventory as in README.md, then run

python3 -B tests/SM-1-loop-inventory/audit-three.py tests/results/sm-loop-inventory

Add --driver tests/results/loop-build/hepcat-loop-formulas for a serial
smoke check of the sample selectors. This does not evaluate the expressions
or rerun any Feynman or MadLoop comparison.

In three-point.tsv, each family is all incoming. Products are amputated
products before contractions. Spin counts include states which may vanish.
Kinematics records open physical decays, threshold, or closed kinematics.
A dash means no dedicated evidence identified. Sources identify related
implementations, including partial products. The SPINAS column refers to
standalone three-point one-loop exports only. Four-point projections are
listed with their limits. References identify tests, fixtures or comparison
drivers, never a validation status. Read the limitation for masses, crossing
and scope. P1 favors open decays and related charge tests. P2 generally
requires continuation. Controls are excluded by color.
"""

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EVIDENCE = ("symbolic_source", "numerical_source", "spinas", "direct_checks",
            "feynman", "madloop")


def records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if None in row or not all(row.values()):
                raise ValueError(f"Missing or extra column in {path} for {row.get('family')}")
            yield row


def read_index(path, structural=False):
    rows = {}
    for row in records(path):
        if structural and row["legs"] != "3":
            continue
        name = row["family"]
        if name in rows:
            raise ValueError(f"Duplicate {name} in {path}")
        rows[name] = row
    return rows


def check_selector(driver, selector):
    p = subprocess.run([driver, "models", "sm", selector, "mathematica"],
                       cwd=ROOT, capture_output=True, text=True, timeout=60)
    text = p.stdout.strip()
    if (p.returncode or not text.startswith("{{ConstructiveDiagrams`Mass[")
            or not text.endswith("}") or "$Failed" in text):
        raise ValueError(f"Could not export {selector} with {driver}\n{p.stderr}\n{text[:160]}")


def continued(ledger):
    """Check that both scales and every independent spin projection are listed."""
    path = "tests/checks/closed-higgs-madloop/projections.csv"
    fields = {"T Z t": "ztt", "T h t": "htt", "W+ W- Z": "zww", "W+ W- h": "hww",
              "Z Z Z": "zzz", "Z Z h": "hzz", "Z h h": "zhh", "h h h": "hhh"}
    if set(fields) != {k for k, r in ledger.items() if r["kinematics"] == "closed"}:
        raise ValueError("Update the pole continuation audit for the closed families")
    expected = set()
    for family, process in fields.items():
        if path not in ledger[family]["madloop"].split(","):
            raise ValueError(f"Missing continued data for {family}")
        # For Z -> t T the selected parent polarization is fixed by the
        # two daughter helicities. The other eight slots vanish by rotation.
        if process[1] == "t":
            pairs = [(g, a+b) for g in ("ew", "qcd") for a in "-+" for b in "-+"]
        else:
            sources = "zxy" if process[0] == "z" else [""]
            ends = "s" if process[1] == "h" else "Lxy"
            pairs = [("ew", p+a+b) for p in sources for a in ends for b in ends]
        expected.update((process, g, spin) for g, spin in pairs)
    found = defaultdict(set)
    with (ROOT / path).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            key = row["process"], row["sector"], row["spin"]
            scale = float(row["mu"])
            if key in found[scale] or not all(math.isfinite(float(row[k])) for k in row
                                              if k.endswith(("_re", "_im"))):
                raise ValueError(f"Invalid continued entry for {key}")
            found[scale].add(key)
    if (len(found) != 2 or max(found) != 2*min(found)
            or any(points != expected for points in found.values())):
        raise ValueError("Incomplete continued MadLoop projections")
    print(f"{len(fields)} closed families, {2*len(expected)} continued MadLoop records")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inventory", type=Path)
    parser.add_argument("--driver", type=Path)
    options = parser.parse_args()
    support = read_index(options.inventory / "families.tsv", structural=True)
    ledger = read_index(HERE / "three-point.tsv")
    if not support or support.keys() != ledger.keys():
        raise ValueError(f"Unmatched families {sorted(support.keys() ^ ledger.keys())}")

    crossings = defaultdict(list)
    for item in records(options.inventory / "crossings.tsv"):
        if item["family"] in support:
            crossings[item["family"]].append(item)
    selectors = set()
    for name, row in ledger.items():
        calc = support[name]
        physical = crossings[name]
        decays = [r["incoming"] + " -> " + r["outgoing"] for r in physical
                  if r["kinematics"] == "decay"]
        if not physical or len(decays) != int(calc["open_decays"]) or len(decays) > 1:
            raise ValueError(f"Unexpected crossing count for {name}")
        threshold = any(r["kinematics"] == "threshold" for r in physical)
        expected = {"role": calc["role"], "products": calc["amputated"],
                    "spin_slots": calc["spin_slots"],
                    "kinematics": decays[0] if decays else ("threshold" if threshold else "closed")}
        for key, value in expected.items():
            if row[key] != value:
                raise ValueError(f"{name} needs {key} = {value}")
        if ((row["role"] == "one-adjoint") != (row["priority"] == "control")
                or row["priority"] not in {"P1", "P2", "control"}):
            raise ValueError(f"Review priority for {name}")
        for field in EVIDENCE:
            for path in row[field].split(","):
                if path != "-" and not (ROOT / path).is_file():
                    raise ValueError(f"Missing evidence for {name} in {field} at {path}")
        if row["sample_selector"] != "-":
            if row["symbolic_source"] == "-":
                raise ValueError(f"No implementation recorded for {name}")
            selectors.update(row["sample_selector"].split())

    candidates = [row for row in ledger.values() if row["role"] != "one-adjoint"]
    kinematics = Counter("open" if " -> " in r["kinematics"] else r["kinematics"]
                         for r in candidates)
    print(f"{len(ledger)} families catalogued, {len(candidates)} candidates, "
          f"{len(ledger) - len(candidates)} color controls")
    print(f"{sum(int(r['products']) for r in candidates)} amputated products, "
          f"{sum(int(r['spin_slots']) for r in candidates)} external spin assignments")
    print(", ".join(f"{n} {key}" for key, n in sorted(kinematics.items())))
    continued(ledger)
    if options.driver:
        for selector in sorted(selectors):
            check_selector(options.driver.resolve(), selector)
        print(f"Exported {len(selectors)} sample Mathematica expressions")
    print("This checks coverage records only. No physics validation is inferred.")


if __name__ == "__main__":
    main()
