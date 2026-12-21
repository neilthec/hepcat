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
from itertools import product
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


def threshold_records(ledger):
    """Check every generated numerator comparison on the two null branches."""
    base = "tests/checks/threshold-madloop/"
    fields = {"A A A": "aaa", "A G G": "agg", "A Z Z": "azz", "A h h": "ahh",
              "A Ne ne": "ane", "A Nm nm": "anm", "A Nl nl": "anl"}
    flavors = "udcsbt"
    paths = {k: "zeros" for k in fields}
    paths["G G G"] = "triplet"
    for f in flavors:
        paths[" ".join(sorted((f.upper(), "G", f)))] = "static"
    for k, name in paths.items():
        if base+name+".csv" not in ledger[k]["madloop"].split(","):
            raise ValueError(f"Missing threshold data for {k}")
    grids = defaultdict(set)
    branches = ("square", "angle")
    signs = (-1, 1)
    for name in fields.values():
        if name in ("azz", "ahh"):
            axes = range(3 if name == "azz" else 1)
            grids["zeros"].update(product([name], ["massive"], (-1, 0, 1), axes, axes))
        else:
            j, k = ((-1,), (1,)) if name.startswith("an") else (signs, signs)
            grids["zeros"].update(product([name], branches, signs, j, k))
    grids["triplet"].update(product(flavors, branches, signs, signs, signs))
    grids["static"].update((f,) for f in flavors)
    for file, expected in grids.items():
        found = defaultdict(set)
        with (ROOT / (base + file + ".csv")).open(encoding="utf-8", newline="") as stream:
            for r in csv.DictReader(stream):
                scale = float(r["mu"])
                key = (r.get("process", r.get("field")),)
                if file != "static":
                    key += (r["branch"], int(r["h1"]), int(r["h2"]), int(r["h3"]))
                if key in found[scale] or not all(math.isfinite(float(x)) for k, x in r.items()
                                                  if k not in ("process", "field", "branch")):
                    raise ValueError(f"Invalid threshold entry for {key}")
                found[scale].add(key)
        if (len(found) != 2 or max(found) != 2*min(found)
                or any(points != expected for points in found.values())):
            raise ValueError(f"Incomplete {file} threshold projections")
    print(f"{len(paths)} threshold families, {2*sum(map(len, grids.values()))} MadLoop records")


def static_records(ledger):
    """Require both pole scales, separate orders and all three W spin bases."""
    base = "tests/checks/static-null-madloop/"
    quarks = "udcsbt"
    charged = quarks + "eml"
    grids = {
        "fermions": ({("A", f, "ew") for f in charged}
                     | {("A", f, "qcd") for f in quarks}
                     | {("G", f, "ew") for f in quarks}),
        "vector": {(sector, p+a+b) for sector in ("bosons", "fermions", "full")
                   for p, a, b in product("tzk", "xyz", "xyz")}}
    paths = {" ".join(sorted((f.upper(), current, f))): "fermions"
             for current, f, _ in grids["fermions"]}
    paths["A W+ W-"] = "vector"
    for k, name in paths.items():
        if base+name+".csv" not in ledger[k]["madloop"].split(","):
            raise ValueError(f"Missing static data for {k}")
    for name, expected in grids.items():
        fields = ("sector", "spin") if name == "vector" else ("current", "field", "sector")
        found = defaultdict(set)
        with (ROOT / (base + name + ".csv")).open(encoding="utf-8", newline="") as stream:
            for row in csv.DictReader(stream):
                key = tuple(row[k] for k in fields)
                scale = float(row["mu"])
                if key in found[scale] or not all(math.isfinite(float(x)) for k, x in row.items()
                                                  if k not in fields):
                    raise ValueError(f"Invalid static entry for {key}")
                found[scale].add(key)
        if (len(found) != 2 or max(found) != 2*min(found)
                or any(points != expected for points in found.values())):
            raise ValueError(f"Incomplete {name} static projections")
    print(f"{len(paths)} static currents, {2*sum(map(len, grids.values()))} more MadLoop records")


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
    threshold_records(ledger)
    static_records(ledger)
    if options.driver:
        for selector in sorted(selectors):
            check_selector(options.driver.resolve(), selector)
        print(f"Exported {len(selectors)} sample Mathematica expressions")
    print("This checks coverage records only. No physics validation is inferred.")


if __name__ == "__main__":
    main()
