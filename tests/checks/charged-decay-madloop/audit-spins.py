#!/usr/bin/env python3
"""Compare each allowed spin's complex pole/B and finite/B in saved decay tables."""

import csv
from itertools import product
from math import isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parent / "charged-decay-reference"
MZ = 91.29214308315318
SPINS = {0: (0,), 1: (-1, 1), 2: (-2, 0, 2)}
# channel label -> (parent, first daughter, second daughter) in the signed table
CHANNELS = {
    "h": {f: ("h", f, f.upper()) for f in "emludscb"},
    "z": {f: ("Z", f, f.upper()) for f in "emludscb"},
    "t": {"t": ("t", "b", "W+"), "T": ("T", "B", "W-")},
    "w": {},
}
for label, up, down in (("e", "ne", "e"), ("m", "nm", "m"), ("l", "nl", "l"),
                        ("u", "u", "d"), ("c", "c", "s")):
    CHANNELS["w"][label + "+"] = ("W+", up, down.capitalize())
    CHANNELS["w"][label + "-"] = ("W-", down, up.capitalize())


def rows(path):
    with path.open(encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source):
            if None in row or not all(row.values()):
                raise ValueError(f"Malformed entry in {path}")
            yield row


def value(row, field):
    x = float(row[field])
    if not isfinite(x):
        raise ValueError(f"Nonfinite {field} in {row}")
    return x


def signed():
    data = {}
    for file in ("reference.csv", "weak.csv"):
        for r in rows(REFERENCE / file):
            f = r.get("first", r.get("field"))
            fields = r["parent"], f, r.get("second", f.upper())
            key = (fields, value(r, "mu"), r["group"].upper(), int(r["h1"]), int(r["h2"]))
            born = value(r, "born")
            if key in data or not born:
                raise ValueError(f"Invalid signed amplitude {key}")
            pole = complex(value(r, "ir_re"), value(r, "ir_im"))
            finite = complex(value(r, "re"), value(r, "im"))
            data[key] = pole / born, finite / born
    return data


def grid(group):
    spin = {"h": 0, "z": 2, "w": 2, "t": 1}[group]
    for name, fields in CHANNELS[group].items():
        sectors = ("EW", "QCD") if fields[1] in "udscbB" else ("EW",)
        for mu, sector, z, parent, h, j in product(
                (MZ, 2*MZ), sectors, (.6, -.27), SPINS[spin], SPINS[1],
                SPINS[2 if group == "t" else 1]):
            # The signed basis orders the antitop daughters as B, W-.
            slot = (name, mu, sector, z, parent, j, h) if name == "T" else (
                name, mu, sector, z, parent, h, j)
            allowed = (abs(h-j) <= spin and
                       (not fields[1].startswith("n") or h == -1) and
                       (not fields[2].startswith("N") or j == 1))
            yield slot, ((fields, mu, sector, h, j) if allowed else None)


def main():
    reference = signed()
    residues = [r for r in rows(HERE / "residues.csv") if r["field"] == "t"]
    top, = residues
    phase = value(top, "imag_F_minus_U")
    if abs(phase - (value(top, "imag_left_F") - value(top, "imag_left_U"))) > 1.e-16:
        raise ValueError("Inconsistent top residues")
    used = set()
    active = excluded = 0
    for group in ("h", "z", "w", "t"):
        expected = dict(grid(group))
        largest = controls = 0.
        allowed = forbidden = 0
        for r in rows(HERE / (group + "-helicity.csv")):
            slot = (r["channel"], value(r, "mu"), r["sector"], value(r, "cosine"),
                    int(r["h1"]), int(r["h2"]), int(r["h3"]))
            if slot not in expected:
                raise ValueError(f"Unexpected or repeated spin {group} {slot}")
            key = expected.pop(slot)
            born = value(r, "born")
            pole = complex(value(r, "single_pole"), value(r, "imag_single_pole"))
            finite = complex(value(r, "finite"), value(r, "imaginary"))
            if key is None:
                error = max(abs(born), abs(pole), abs(finite))
                if error > 1.e-24:
                    raise ValueError(f"Forbidden spin {group} {slot} has residual {error}")
                forbidden += 1
                controls = max(controls, error)
                continue
            if born <= 0:
                raise ValueError(f"Missing Born term {group} {slot}")
            p, v = reference[key]
            # One external top contributes half the left residue to V/B.
            delta = .5j*phase if group == "t" and r["sector"] == "EW" else 0
            error = max(abs(pole/(2*born) - p), abs(finite/(2*born) + delta - v))
            if not error < 5.e-13:
                raise ValueError(f"Spin {group} {slot} differs in loop/tree by {error}")
            largest = max(largest, error)
            allowed += 1
            used.add(key)
        if expected:
            raise ValueError(f"Missing spin {group} {next(iter(expected))}")
        print(f"{group}  {allowed:3} ratios, max {largest:.3g}   "
              f"{forbidden:3} forbidden, max {controls:.3g} GeV^2")
        active += allowed
        excluded += forbidden
    if used != reference.keys() or (len(used), active, excluded) != (276, 1384, 312):
        raise ValueError("Incomplete signed reference or spin coverage")
    print(f"Matched {active} spin ratios to {len(used)} signed amplitudes. "
          f"Checked {excluded} forbidden slots separately.")


if __name__ == "__main__":
    main()
