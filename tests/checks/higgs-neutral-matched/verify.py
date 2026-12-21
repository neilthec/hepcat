#!/usr/bin/env python3
"""Compare the two independent reference CSVs in this directory."""
import csv
from itertools import product
from math import pi, sqrt, isfinite
from pathlib import Path

here = Path(__file__).resolve().parent


def cross_check():
    table = (here.parents[2]/"models/vars1.mdl").read_text()
    p = {k.strip(): float(x) for k, x, *_ in
         (line.split("|") for line in table.splitlines()[3:] if "|" in line)}
    vev = 2*p["SW"]*p["MW"]/p["EE"]
    mz2 = p["MW"]**2/(1-p["SW"]**2)
    with (here/"feynman.csv").open() as stream:
        factors = {(r["channel"], r["field"]): complex(float(r["re"]), float(r["im"]))
                   for r in csv.DictReader(stream)}
    with (here/"madloop.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 56 or len(factors) != 29:
        raise ValueError("Incomplete table")
    for name in ("aa", "za", "gg"):
        fields = "tbcsud" + ("" if name == "gg" else "emlW")
        total = factors[name, "total"]
        value = sum(factors[name, f] for f in fields)
        if not abs(value-total) < 1.e-14*abs(total):
            raise ValueError("Bad field sum in "+name)
        g = p["GG"] if name == "gg" else p["EE"]
        norm = g**2*(p["Mh"]**2-(mz2 if name == "za" else 0))/(16*pi**2*vev)
        ref = norm*total
        colors = 8 if name == "gg" else 1
        expected = set(product((p["MW"], 2*p["MW"]), (1., .6),
                               (-2, 0, 2) if name == "za" else (-2, 2), (-2, 2)))
        err = []
        for row in rows:
            if row["channel"] != name:
                continue
            h1, h2 = int(row["h1"]), int(row["h2"])
            expected.remove((float(row["mu"]), float(row["cosine"]), h1, h2))
            predicted = ref if h1 == h2 else 0
            actual = complex(float(row["re"]), float(row["im"]))
            err.append(abs(actual-predicted)/abs(ref))
            err.append(abs(float(row["square"])/colors-abs(predicted)**2)/abs(ref)**2)
        if expected or not all(map(isfinite, err)) or max(err) > 1.e-11:
            raise ValueError("Signed amplitude or color sum mismatch in "+name)
        print(name, "max complex and square residuals", max(err[::2]), max(err[1::2]))


if __name__ == "__main__":
    cross_check()
