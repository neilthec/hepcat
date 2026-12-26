"""Verify a single nine-point SM family against the original frozen expressions.

The signed numerical reference and MadGraph both have to use the graphs
saved *before* validation. Every helicity must have its own residue report.
The output counts comparisons, including any precision rechecks only once.
"""
from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import tempfile


HERE = Path(__file__).resolve().parent
previous = runpy.run_path(str(HERE.parent / "SM-7-point/verify.py"))
POINTS = 100_000


def frozen_family(frozen, legs):
    family = previous["members"](legs, leg_count=9)
    indices = {label: n for n, label in enumerate(family)}
    # Recreate the expected manifest from model 1, independently of the
    # caller's archive. The model builder checks every row and its digest.
    with tempfile.TemporaryDirectory() as temp:
        seeds = Path(temp) / "seeds"
        previous["seed_catalog"]["build"](HERE.parents[1] / "models", seeds)
        manifest = json.loads((seeds / "sewing-inputs.json").read_bytes())
    graphs = previous["construction"](frozen, family, indices, manifest, {"FROZEN"})
    if graphs.keys() != family.keys():
        raise ValueError("Missing helicity in the original archive")
    return family, graphs


def internal(cuts, frozen, family, seed):
    check = runpy.run_path(str(HERE / "check_cuts.py"))["check"]
    totals = Counter()
    for n, legs in enumerate(family.values()):
        source = frozen / "expressions" / f"{n}.expr"
        totals.update(check(cuts / str(n), n, seed, legs, frozen=source))
    if totals["finite_points"] != len(family) * POINTS:
        raise ValueError("Incomplete numerical finiteness checks")
    return dict(totals)


def verify(frozen, signed, mg, cuts, legs, seed):
    family, graphs = frozen_family(frozen, legs)
    result = previous["verify"](signed, mg, legs, POINTS, seed, leg_count=9)
    if result["graphs"] != {h: record[0] for h, record in graphs.items()}:
        raise ValueError("The validation graphs differ from the original sewn expressions")
    if (result["signed_comparisons"] != len(family) * POINTS or
            result["madgraph_comparisons"] != (len(family) + 1) * POINTS):
        raise ValueError("Missing signed or squared comparisons")
    result["internal"] = internal(cuts, frozen, family, seed)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=Path, required=True)
    parser.add_argument("--signed", type=Path, nargs="+", required=True)
    parser.add_argument("--mg", type=Path, required=True)
    parser.add_argument("--cuts", type=Path, required=True)
    parser.add_argument("--legs", nargs=9, required=True)
    parser.add_argument("--seed", type=int, required=True)
    print(json.dumps(verify(**vars(parser.parse_args())), allow_nan=False, indent=2))
