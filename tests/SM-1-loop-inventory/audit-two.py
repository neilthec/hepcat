#!/usr/bin/env python3
"""Cross-check two-point model coverage against the C++ inventory and the signed probes."""
import csv
from itertools import product
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EW = {"A A": "AA", "A Z": "AZ", "Z Z": "ZZ", "W+ W-": "WW", "h h": "HH"}


def expected(field):
    if field in EW.values():
        for sector, point, part in product(
            ("full", "bosons", "fermions"),
            ["space", "time", "high", "pole"] + (["zero"] if field == "AZ" else []),
            ("T", "dT") if field == "HH" else ("T", "dT", "P", "dP"),
        ):
            yield "ew", field, sector, point, part
    else:
        sectors = ["full", "weak"]
        if not field.startswith("n"):
            sectors.append("qed")
        if field in set("udcsbt"):
            sectors.append("qcd")
        for sector, point in product(sectors, ("space", "time", "high", "pole")):
            for part in ["L", "R", "S", "dL", "dR", "dS"] + (["dm", "ZL", "ZR"] if point == "pole" else []):
                yield "open", field, sector, point, part


def main(directory):
    def table(p):
        with p.open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if None in row or not all(row.values()):
                    raise ValueError(f"Malformed entry in {p}")
                yield row

    inventory = {r["family"]: r for r in table(directory/"families.tsv") if r["legs"] == "2"}
    missing = set(inventory)
    fields = set()
    for r in table(HERE/"two-point.tsv"):
        name = r["family"]
        if name not in missing or inventory[name]["role"] != r["role"] or inventory[name]["amputated"] != r["products"]:
            raise ValueError(f"Unexpected family, role or product count for {name}")
        missing.remove(name)
        for k in ("symbolic_source", "numerical_source", "spinas", "direct_checks", "independent_evidence"):
            for item in r[k].split(","):
                if not item.startswith(("csource/", "tests/")) or ".." in Path(item).parts or not (ROOT/item).is_file():
                    raise ValueError(f"Missing source or evidence for {name} in {k}: {item}")
        if r["role"] == "one-adjoint" or name in {"G G", "A h", "Z h"}:
            continue
        if "model-two-reference/two.csv" not in r["independent_evidence"]:
            raise ValueError(f"Missing signed transfer samples for {name}")
        fields.add(EW.get(name, name.split()[-1]))
    if missing or len(fields) != 17:
        raise ValueError(f"Check model coverage. Missing {sorted(missing)}, signed species {sorted(fields)}")
    needed = {entry for field in fields for entry in expected(field)}
    with (ROOT/"tests/checks/model-two-reference/two.csv").open() as f:
        for row in csv.DictReader(f):
            key = tuple(row[col] for col in ("kind", "field", "sector", "point", "projection"))
            if key not in needed or not all(math.isfinite(float(row[n])) for n in ("s", "uv", "ir", "re", "im")):
                raise ValueError(f"Invalid or duplicate sample {key}")
            needed.remove(key)
    if needed:
        raise ValueError(f"Missing two-point samples {sorted(needed)[:3]}")
    print("20 two-point candidates, three single-adjoint controls. Signed transfer grids complete.")
    print("Evidence audit only. Use sm_model_two and sm_two_point_spinas to replay the calculations.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
