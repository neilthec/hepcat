#!/usr/bin/env python3
"""Select one signed-passing sewing family per sector for external checks.

Run after the paired campaign for a multiplicity. Set up the same engine
environment as for compare-sewing.py external. The zero-based sector index
uses the order in the manifest. Each selection and its outcome is retained.
"""
import argparse
import csv
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


def choose(manifest, output, sector_index, points):
    sectors = {}
    with manifest.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            species = tuple(p.split(".")[0] for p in row["legs"].split(","))
            families = sectors.setdefault(row["sector"], defaultdict(list))
            families[species].append(row)
    name = list(sectors)[sector_index]
    families = sectors[name]
    eligible = []
    for species, rows in families.items():
        helicities = {r["legs"] for r in rows}
        if len(helicities) != len(rows) or len(rows) != 2 ** sum(p in {"A", "G"} for p in species):
            raise ValueError("Incomplete helicity inventory for " + ",".join(species))
        for row in rows:
            file = output / row["case"] / "sewing" / "result.json"
            if not file.exists():
                break
            receipt = json.loads(file.read_text())
            if (receipt["status"] != "PASS" or receipt["final_method"] != "sewing"
                    or receipt["legs"] != row["legs"] or receipt["points"] < points):
                break
        else:
            eligible.append(rows)
    # Deterministic across reruns. Pick the middle eligible family in the
    # existing inventory order, independently of external engine outcomes.
    selected = eligible[len(eligible) // 2] if eligible else []
    return dict(sector=name, families=len(families), eligible=len(eligible),
                case_rows=selected, status="SELECTED" if selected else "NO_SIGNED_FAMILY")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("root", "manifest", "binary", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--sector-index", type=int, required=True)
    parser.add_argument("--points", type=int, default=100000)
    parser.add_argument("--seed", type=int, default=961813)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--with-calchep", action="store_true", help="Include CalcHEP at six points, as at four and five")
    a = parser.parse_args()
    if min(a.points, a.seed, a.workers) < 1 or a.sector_index < 0:
        parser.error("Supply positive run settings and a nonnegative sector index.")
    result = choose(a.manifest, a.output, a.sector_index, a.points)
    out = a.output / "external-sectors"
    out.mkdir(exist_ok=True)
    receipt = out / (result["sector"] + ".json")
    with receipt.open("x") as f:
        json.dump(result, f, indent=2)
    if not result["case_rows"]:
        print(result["sector"], "has no complete signed family", flush=True)
        return 1
    family = result["case_rows"][0]
    cmd = [sys.executable, str(Path(__file__).with_name("compare-sewing.py")), "external",
           "--root", str(a.root), "--binary", str(a.binary), "--manifest", str(a.manifest),
           "--index", family["index"], "--output", str(a.output), "--points", str(a.points),
           "--seed", str(a.seed), "--workers", str(a.workers), "--method", "sewing"]
    if a.with_calchep:
        cmd.append("--with-calchep")
    result["exit_code"] = subprocess.run(cmd).returncode
    result["status"] = "PASS" if result["exit_code"] == 0 else "EXTERNAL_INCOMPLETE"
    temp = receipt.with_suffix(".tmp")
    temp.write_text(json.dumps(result, indent=2) + "\n")
    temp.replace(receipt)
    return result["exit_code"]


if __name__ == "__main__":
    raise SystemExit(main())
