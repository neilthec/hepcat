"""Check the signed and MadGraph reports for one eight-point SM family.

Use the same directory for --signed and --mg for a combined run, or pass
all separate signed run directories to --signed. Each comparison must use
the same frozen graph for a given helicity. This check is independent of
the availability of lower-point amplitudes for residue tests.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import runpy


# Both drivers write the same archives and numerical reports. Keep one set
# of rules for split runs, precision replays and the exact-zero tolerance.
common = runpy.run_path(str(Path(__file__).resolve().parents[1] / "SM-7-point/verify.py"))
table = common["table"]
graph = common["graph"]
construction = common["construction"]
signed_check = common["signed_check"]
madgraph_check = common["madgraph_check"]


def members(legs):
    return common["members"](legs, leg_count=8)


def verify(signed: list[Path], mg: Path, legs: list[str], points: int, seed: int,
           *, signed_points=None, signed_seed=None):
    return common["verify"](signed, mg, legs, points, seed, leg_count=8,
                            signed_points=signed_points, signed_seed=signed_seed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--signed", type=Path, nargs="+", required=True)
    parser.add_argument("--mg", type=Path, required=True)
    parser.add_argument("--legs", nargs=8, required=True)
    parser.add_argument("--points", type=int, default=100000)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--signed-points", type=int)
    parser.add_argument("--signed-seed", type=int)
    print(json.dumps(verify(**vars(parser.parse_args())), allow_nan=False))
