"""Canonical finite two-particle scattering channels and angular grid."""
from pathlib import Path
from itertools import product, combinations_with_replacement
from math import sqrt
import csv

HERE = Path(__file__).resolve().parent
CHECKS = HERE.parent.parent / "checks"
ENERGY = 500
LIMIT = 0.8
ORDERS = (8, 16)
NEUTRINOS = ("ne", "nm", "nl")
ZERO = {"A A A h", "A h h h", "G G A h", *("G G "+v+" "+v.capitalize() for v in NEUTRINOS)}


def channels():
    # Define independent physical crossings and check the channel list
    # against the all-incoming inventory. Keep the nulls at the end.
    rows = []
    for bosons in combinations_with_replacement(("A", "Z", "h"), 4):
        rows.append(" ".join(bosons))
    for pair in [*combinations_with_replacement(("A", "Z", "h"), 2), ("W+", "W-")]:
        rows.append("G G "+" ".join(pair))
    rows.extend("G G G "+x for x in ("A", "Z", "h"))
    rows.extend(f"G G {x} {x.capitalize()}" for x in ("e", "m", "l", *NEUTRINOS))
    for a, b in combinations_with_replacement(("A", "Z", "h"), 2):
        rows.extend(f"{a} {b} {x} {x.capitalize()}" for x in NEUTRINOS)
    for a, b in combinations_with_replacement(NEUTRINOS, 2):
        rows.append(f"{a} {a.capitalize()} {b} {b.capitalize()}")
    rows.sort(key=lambda s: s in ZERO)
    with (HERE.parent/"four-point.tsv").open() as f:
        table = {r["family"]:r for r in csv.DictReader(f, delimiter="\t") if r["role"] != "one-adjoint"}
    keys = {" ".join(sorted(p.split())) for p in rows}
    if (len(rows) != 55 or len(keys) != 55 or keys-table.keys() or
            {k for k in table if table[k]["role"]=="no-tree"}-keys or
            not ZERO.issubset(rows)):
        raise ValueError("Changed canonical IR-finite inventory")
    return rows


def weight(legs):
    # Inverting the process must not change its perturbative order.
    others = sorted(x for x in legs if x.lower() not in NEUTRINOS)
    interference = (not others or others in (["Z","Z"],["Z","h"]) or
                    "".join(others) in {"ZZZZ","ZZhh","hhhh"})
    return "Born + 2 Re(Born* virtual)" if interference else "loop squared"


def angles():
    import numpy as np
    for order in ORDERS:
        x,w = np.polynomial.legendre.leggauss(order)
        for z,weight in zip(x,w):
            yield order, float(z*LIMIT), float(weight*LIMIT)


if __name__=="__main__":
    for i, legs in enumerate(channels()):
        print(i,legs)
