#!/usr/bin/env python3
"""Emit all labeled SM five-point helicities for the direct sewing campaign.

Run from the checkout with
  python3 tests/SM-5-point/physical-inventory.py --output tests/results/sm5.tsv

Retain the five-point example's crossing and particle order. Check the complete
inventory against the independent elementary tree enumeration used at six
points. A missing model-2 amplitude never removes an assignment from this run.
"""

import argparse
import csv
import json
import runpy
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def labeled_rows(root):
    tree_inventory = runpy.run_path(str(root / "tests/SM-6-point/inventory.py"))["inventory"]
    expected = {(sector, family, helicity): sorted(particles.split(","))
                for sector, family, helicity, particles, _ in tree_inventory(root, 5)}
    source = json.loads((root / "tests/SM-5-point/inventory.json").read_text())
    rows = []
    for family in source["Families"]:
        for assignment in family["HelicityAssignments"]:
            legs = assignment["Particles"]
            if [p.split(".")[0] for p in legs] != family["Particles"]:
                raise ValueError(f"Inconsistent ordering in {family['ID']}")
            signs = "".join(p[-1] for p in legs if p in {"A.+", "A.-", "G.+", "G.-"})
            key = (family["Sector"], family["ID"], signs or "none")
            if expected.pop(key, None) != sorted(legs):
                raise ValueError(f"Unexpected or duplicated assignment {key} {legs}")
            rows.append((*key, ",".join(legs)))
    if expected:
        raise ValueError(f"Missing labeled assignments including {next(iter(expected))}")

    signatures = {tuple(sorted(row[3].split(","))) for row in rows}
    saved = set()
    with (root / "models/amps2.mdl").open() as model:
        for line in model:
            fields = [field.strip() for field in line.split("|")]
            if len(fields) == 7 and fields[0] != "P1" and all(fields[:5]):
                saved.add(tuple(sorted(fields[:5])))
    if not saved or saved - signatures:
        raise ValueError(f"Check five-point coverage of model 2. Uncovered rows {saved - signatures}")
    print(f"{len({row[1] for row in rows})} families, {len(rows)} labeled cases, "
          f"{len(signatures)} distinct signatures. Covered {len(saved)} stored signatures.")
    for signature in sorted(signatures - saved):
        print("Included despite no stored amplitude", ",".join(signature))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    inventory = labeled_rows(args.root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("sector", "family", "helicity", "legs"))
        writer.writerows(inventory)
