#!/usr/bin/env python3
"""Compare Dirac contractions of CalcHEP-generated diagrams with saved or freshly evaluated QED model rates."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import tempfile

from contractions import labeled_trees, tree_rate
from enumerate_trees import build_extended, digest, enumerate_process, tree_digest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]


def relative(a, b):
    if not math.isfinite(a) or not math.isfinite(b):
        raise ValueError("Nonfinite matrix element")
    return abs(a-b)/max(abs(a), abs(b)) if a or b else 0.


def current_model_rates(directory, n, pairs):
    rates = {}
    for model in (4, 5):
        file = directory/f"{n}-{pairs}-{model}.tsv"
        with file.open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                if (int(row["legs"]), int(row["pairs"]), int(row["model"])) != (n, pairs, model):
                    raise ValueError(f"Incorrect family or model in {file}")
                key = (int(row["seed"]), model)
                if key in rates:
                    raise ValueError(f"Duplicate event {key} in {file}")
                rates[key] = float(row["rate"])
    return rates


def check_family(args, stock, extended, family, points, references):
    n, pairs = family["legs"], family["pairs"]
    records = enumerate_process(stock, stock/"bin/s_calchep", args.calchep_model, n, pairs)
    if (records is None) != (n == 9):
        raise ValueError(f"Unexpected process support for stock CalcHEP: {n} legs, {pairs} pairs")
    if extended:
        larger = enumerate_process(stock, extended/"bin/s_calchep", args.calchep_model, n, pairs, True)
        if n < 9 and larger != records:
            raise ValueError("Stock and extended generators returned different trees")
        records = larger
    if tree_digest(records) != family["tree_sha256"]:
        raise ValueError(f"Generated unsquared tree list differs at {n} legs, {pairs} pairs")
    trees, physical = labeled_trees(records, n, pairs)
    if len(trees) != family["labeled_diagrams"]:
        raise ValueError("Unexpected labeled diagram count")
    models = current_model_rates(args.model_output, n, pairs) if args.model_output else {}
    errors = []
    for point in points:
        seed = point["seed"]
        states = 1 << n
        block = min(64, states) if n == 9 else states
        rate = sum(tree_rate(trees, physical, point["all_incoming"], first=i, stop=i+block)
                   for i in range(0, states, block))
        reference = references[n, pairs, seed]
        other = {"MadGraph": float(reference["mg_rate"])}
        if reference["calchep_rate"]:
            other["native_CalcHEP"] = float(reference["calchep_rate"])
        for model in (4, 5):
            value = models[seed, model] if args.model_output else point[f"model_{model}"]
            other[f"model_{model}"] = value
        differences = {name: relative(rate, value) for name, value in other.items()}
        if max(differences.values()) > args.tolerance:
            raise ValueError(f"Failed {n} legs, {pairs} pairs, seed {seed}: {differences}")
        errors.append({"seed": seed, "rate": rate, "relative": differences})
    generator = "stock" if n < 9 else "extended"
    print(f"{n} legs, {pairs} pairs, {len(trees)} labeled diagrams, {generator} generator: "
          f"maximum relative difference {max(max(p['relative'].values()) for p in errors):.3g}", flush=True)
    return {"legs": n, "pairs": pairs, "generator": generator, "events": errors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calchep", required=True, type=Path, help="built stock CalcHEP 3.9.2 root")
    reference_model = REPO/"models/reference/calchep"
    if not reference_model.is_dir():
        reference_model = REPO/"tests/reference-models/calchep"
    parser.add_argument("--calchep-model", type=Path, default=reference_model)
    parser.add_argument("--samples", type=Path, default=HERE/"events.jsonl")
    parser.add_argument("--summary", type=Path, default=HERE/"measurements.json")
    parser.add_argument("--references", type=Path, default=HERE.parent/"reference/rates.tsv.gz")
    parser.add_argument("--model-output", type=Path, help="fresh per-family TSV folder from ../run.py")
    parser.add_argument("--extended", action="store_true", help="rebuild a private generator and include nine legs")
    parser.add_argument("--family", nargs=2, type=int, action="append", metavar=("LEGS", "PAIRS"))
    parser.add_argument("--output", type=Path, help="write all rates and differences to this JSON path")
    parser.add_argument("--tolerance", type=float, default=1e-9)
    args = parser.parse_args()
    if not math.isfinite(args.tolerance) or args.tolerance < 0:
        parser.error("--tolerance must be finite and nonnegative")
    stock = args.calchep.resolve()
    summary = json.loads(args.summary.read_text())
    events = [json.loads(line) for line in args.samples.read_text().splitlines()]
    opener = gzip.open if args.references.suffix == ".gz" else open
    with opener(args.references, "rt") as stream:
        references = {(int(r["legs"]), int(r["pairs"]), int(r["seed"])): r
                      for r in csv.DictReader(stream, delimiter="\t")}
    known = {(f["legs"], f["pairs"]) for f in summary["families"]}
    selected = set(map(tuple, args.family)) if args.family else known
    if selected - known or (args.family and any(n == 9 for n, _ in selected) and not args.extended):
        parser.error("Select a recorded family; nine legs require --extended")
    report = {"stock_executable_sha256": digest(stock/"bin/s_calchep"),
              "model_rates": "fresh per-family TSV" if args.model_output else "recorded publication models"}
    print("Model rate input:", report["model_rates"], flush=True)
    with tempfile.TemporaryDirectory() as temp:
        extended = Path(temp) if args.extended else None
        if extended:
            report["extended_build"] = build_extended(stock, extended)
        report["families"] = []
        for family in summary["families"]:
            k = family["legs"], family["pairs"]
            if k not in selected or (k[0] == 9 and not args.extended):
                continue
            points = [p for p in events if (p["legs"], p["pairs"]) == k]
            if len(points) != 2 or points[1]["seed"] != points[0]["seed"]+1:
                raise ValueError(f"Missing the two source events for family {k}")
            report["families"].append(check_family(args, stock, extended, family, points, references))
    if args.output:
        args.output.write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    main()
