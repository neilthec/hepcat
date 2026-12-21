#!/usr/bin/env python3
"""Check the four-point one-loop coverage ledger against the model 1 C++ inventory.

Run from the repository root after generating the inventory in README.md.

python3 -B tests/SM-1-loop-inventory/audit-four.py tests/results/sm-loop-inventory

The ledger counts all-incoming families once. Its spin and crossing columns
are targets, independent of the number of points in each reference test.
A dash marks no dedicated evidence found. Source paths name related APIs,
including incomplete ones. The SPINAS column identifies a virtual export
interface, including ones that link to HEPCAT for the loop. It does not
guarantee coverage of every channel, input mass or crossing.

virtual_scope
  assignments       structural loop inventory only
  proper            proper bosonic products without full assembly
  insertion         two-point insertion between external currents
  mass-limit        a projection requiring different masses
  numerical-loop    numerical amplitude, incomplete symbolic assembly
  renormalized-EW   electroweak virtual API for a stated crossing
  renormalized-QCD  pure QCD four-gluon scattering
  gluon+EW          electroweak and strong orders for a stated crossing
  loop-induced      leading virtual with no Born contribution
  color-control     single adjoint excluded by color

external_scope describes the strongest listed independent test or driver.
  alternate-input   other masses or a limiting kinematics
  model-subset      an insertion or another restricted contribution
  model-weak        weak terms in MadLoop, signed EW terms in a separate test
  model-QCD         complete QCD comparison for a stated crossing
  model-QCD+weak    separate QCD and weak MadLoop tests
  model-QCD+weak-photo  separate QCD, weak and photonic MadLoop tests
  model-loop        squared loop amplitude including null controls
  model-EW          complete EW virtual interference for a sampled crossing
  model-QCD+EW      separate virtual QCD and complete EW interference tests

For a nonzero tree the interference tests a projection of the virtual
amplitude. For tree zeros the signed coefficients and leading squares
have separate checks. Independent tests at alternate inputs and checks
on individual pieces never substitute for all orders at the model masses.
Consult the coverage and gap columns before quoting a result. This script
checks the ledger and its evidence files. It neither replays the physics
tests nor counts any family as validated.
"""

import argparse
from functools import lru_cache
import re
import csv
from collections import Counter, defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BOSONS = {"A", "G", "Z", "h", "W+", "W-"}
QUARKS = set("udcsbt")
VIRTUAL = {"assignments", "proper", "insertion", "mass-limit",
           "numerical-loop", "renormalized-EW", "renormalized-QCD", "gluon+EW", "loop-induced", "color-control"}
EXTERNAL = {"-", "alternate-input", "model-subset", "model-weak",
            "model-QCD", "model-QCD+weak", "model-QCD+weak-photo", "model-EW", "model-QCD+EW", "model-loop"}
PATHS = ("symbolic_source", "numerical_source", "spinas", "direct_checks",
         "feynman", "madloop")


def records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if None in row or not all(row.values()):
                raise ValueError(f"Malformed record in {path} for {row.get('family')}")
            yield row


def index(path, inventory=False):
    out = {}
    for row in records(path):
        if inventory and row["legs"] != "4":
            continue
        name = row["family"]
        if len(name.split()) != 4 or name in out:
            raise ValueError(f"Invalid or duplicate family {name} in {path}")
        out[name] = row
    return out


def sector(name):
    legs = name.split()
    if legs.count("G") == 1 and not any(i.lower() in QUARKS for i in legs):
        return "control"
    return {0: "bosons", 2: "one-pair", 4: "two-pairs"}[sum(i not in BOSONS for i in legs)]


def sample_rows(path, family):
    """Resolve the family key in shared reference files, not just the path."""
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if None in row or None in row.values():
                raise ValueError(f"Malformed reference {path}")
            group = path.parent.name
            key = row.get("channel")
            if group in {"pair-gluon-reference", "neutral-pair-reference", "neutral-pair-madloop",
                         "exchange-pair-reference", "exchange-pair-madloop",
                         "charged-pair-full-reference", "charged-pair-full-madloop"}:
                if annihilation(row["beam"], row["field"]) != family:
                    continue
            elif group.startswith("quark-pair-"):
                b, f = row["beam"], row["field"]
                if path.name.startswith("charged"):
                    down = {"u": "d", "c": "s", "t": "b"}
                    name = " ".join(sorted((b, down[b].upper(), f.upper(), down[f])))
                else:
                    name = annihilation(b, f)
                if name != family:
                    continue
            elif group.startswith("neutrino-boson-"):
                f = row["field"]
                if " ".join(sorted([f, f.capitalize(), *row["process"]])) != family:
                    continue
            elif group.startswith(("neutral-boson-", "neutral-elastic-")):
                if " ".join(sorted(row["process"])) != family:
                    continue
            elif group.startswith("gluon-current-"):
                if " ".join(sorted(("G", "G", "G", row["pair"][1]))) != family:
                    continue
            elif group.startswith("gluon-boson-"):
                label = row["pair"]
                daughters = ["W+", "W-"] if label == "W+W-" else list(label)
                if " ".join(sorted(["G", "G"] + daughters)) != family:
                    continue
            elif group.startswith("gluon-lepton-"):
                f = row["field"]
                if " ".join(sorted(("G", "G", f, f.capitalize()))) != family:
                    continue
            elif group.startswith("elastic-pair-"):
                if row["beam"] != row["field"] or annihilation(row["beam"], row["field"]) != family:
                    continue
            elif group.startswith("semileptonic-current-"):
                if semileptonic(row["beam"], row["field"]) != family:
                    continue
            elif group.startswith("leptonic-current-"):
                i, j = row["beam"], row["field"]
                if " ".join(sorted(("n"+i, i.upper(), "N"+j, j))) != family:
                    continue
            elif group == "pair-gluon-madloop":
                if annihilation(row["lepton"], row["quark"]) != family:
                    continue
            elif group == "ew-four-madloop":
                if path.name.startswith("current-"):
                    keys = {"m": "E Nm m ne", "u": "E U d ne"}
                    if keys.get(key) != family:
                        continue
                else:
                    beam = "e" if path.name.startswith("charged-") else "ne"
                    field = "nm" if key == "cross" else key
                    if annihilation(beam, field) != family:
                        continue
            elif group == "ew-pair-madloop":
                if annihilation("ne" if key.startswith("n") else "e", key[1:]) != family:
                    continue
            elif group == "ew-pair-nlo-reference":
                if annihilation("e", row["field"]) != family or float(row["me"]) != 0.0005:
                    continue
            elif group in {"ew-pair-weak-madloop", "ew-photonic-madloop"}:
                if not key.startswith("e") or annihilation("e", key[1:]) != family:
                    continue
            elif group in {"ew-ww-box-reference", "ew-ww-full-madloop"}:
                if family != "E W+ W- e" or row["beam"] != "e":
                    continue
            elif group == "open-madloop" and path.name == "virtual.csv":
                if family != "E T e t" or key != "eett":
                    continue
            yield row


def semileptonic(beam, up):
    if beam.isupper() != up.isupper():
        raise ValueError("Inconsistent lepton and quark charges")
    down = {"u": "d", "c": "s", "t": "b"}[up.lower()]
    nu = ("N" if beam.isupper() else "n") + beam.lower()
    return " ".join(sorted((nu, beam.swapcase(), up.swapcase(),
                            down.upper() if beam.isupper() else down)))


def annihilation(beam, field):
    return " ".join(sorted((beam, beam.capitalize(), field, field.capitalize())))


# The same capture contains many species, color coefficients and orders.
# Index once per file, so each family is checked against its own rows.
@lru_cache(maxsize=None)
def boson_samples(path):
    groups = defaultdict(lambda: defaultdict(set))
    group = path.parent.name
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if None in row or None in row.values():
                raise ValueError(f"Malformed reference {path}")
            if group.startswith(("four-gluon-", "gluon-elastic-")):
                legs = ["G"] * 4
            else:
                pair = row["process"]
                legs = re.findall(r"W[+-]|[AGZh]", pair)
                if "".join(legs) != pair:
                    raise ValueError(f"Invalid boson labels in {path}")
                if "field" in row:
                    f = row["field"]
                    if pair.startswith(("W+", "W-")) and pair != "W+W-":
                        lower = {"ne": "e", "nm": "m", "nl": "l", "u": "d", "c": "s", "t": "b"}
                        d = lower[f.lower()]
                        if f[0].isupper() != pair.startswith("W-"):
                            raise ValueError(f"Wrong charge in {pair} -> {f} in {path}")
                        legs += [f.lower(), d.upper()] if f[0].isupper() else [f.capitalize(), d]
                    else:
                        legs += [f, f.capitalize()]
            family = " ".join(sorted(legs))
            point = (float(row["energy"]), float(row["cosine"]), float(row["mu"]))
            order = row.get("sector", "")
            color = row.get("color", "")
            spin = tuple(row.get("h"+str(i), row.get("p"+str(i))) for i in range(1, 5))
            seen = groups[family][point, order, color]
            if spin in seen:
                raise ValueError(f"Duplicate spin {spin} for {family} in {path}")
            seen.add(spin)
    return groups


def check_boson_samples(path, family, entry):
    rows = boson_samples(path).get(family, {})
    averaged = path.name.endswith("averaged.csv")
    slots = 1 if averaged else int(entry["spin_slots"])
    group = path.parent.name
    quarks = entry["sector"] == "one-pair" and entry["virtual_scope"] == "gluon+EW"
    orders = 2 if quarks and group.endswith("-reference") else 1
    colors = 1
    if not averaged:
        if group == "four-gluon-reference":
            colors = 6
        elif group == "gluon-quark-reference" and family.split().count("G") == 2:
            colors = 3
    points = {k[0] for k in rows}
    if group == "gluon-elastic-madloop" and path.name == "zero-born.csv":
        # The physical outgoing helicities have the opposite sign in
        # the all-incoming convention. The two-in, two-out tree survives
        # precisely when the two helicity sums agree.
        from itertools import product
        zeros = {h for h in product(("-2", "2"), repeat=4)
                 if int(h[0])+int(h[1]) != int(h[2])+int(h[3])}
        if len(rows) != 3 or len(points) != 3 or any(s != zeros for s in rows.values()):
            raise ValueError(f"Incomplete leading loop square for {family} in {path}")
        return
    if len(points) != 3 or len(rows) != 3*orders*colors or any(len(s) != slots for s in rows.values()):
        raise ValueError(f"Incomplete boson comparison for {family} in {path}")
    if orders == 2 and {k[1] for k in rows} != {"ew", "qcd"}:
        raise ValueError(f"Missing coupling order in {path}")
    if not averaged and any(None in s for spins in rows.values() for s in spins):
        raise ValueError(f"Missing spin labels for {family} in {path}")


def check_samples(path, family, entry):
    if path.parent.name.startswith(("neutral-charged-", "charged-current-boson-",
                                    "charged-boson-", "gluon-quark-", "four-gluon-",
                                    "gluon-elastic-")):
        return check_boson_samples(path, family, entry)
    # Inspect only the completeness of the named sample. The C++ comparisons
    # test the pole coefficients, masses, spin conventions and interference.
    grids = defaultdict(set)
    count = 0
    for row in sample_rows(path, family):
        count += 1
        if (entry["external_scope"].startswith("model-") and "h1" in row
                and path.parent.name not in {"ew-four-madloop", "ew-pair-madloop"}):
            point = row["energy"], row.get("cosine", row.get("costheta")), row.get("mu")
            spin = tuple(int(row["h" + str(i)]) for i in range(1, 5))
            if path.parent.name == "quark-pair-reference":
                point += row["sector"], row["color"]
            if spin in grids[point]:
                raise ValueError(f"Duplicate spin in {family} at {point} in {path}")
            grids[point].add(spin)
    if path.parent.name.startswith(("gluon-boson-", "gluon-current-", "neutral-boson-", "neutral-elastic-")):
        spins = 1 if path.name == "averaged.csv" else int(entry["spin_slots"])
        if count != 3*spins:
            raise ValueError(f"Incomplete boson pair comparison for {family} in {path}")
    if path.parent.name.startswith("neutrino-boson-"):
        spins = 1 if path.name.endswith("averaged.csv") else int(entry["spin_slots"])
        if count != 3*spins:
            raise ValueError(f"Incomplete neutrino comparison for {family} in {path}")
    if path.parent.name.startswith("gluon-lepton-"):
        spins = (16 if path.name == "reference.csv" else
                 1 if path.name == "averaged.csv" else int(entry["spin_slots"]))
        if count != 3*spins:
            raise ValueError(f"Incomplete gluon fusion comparison for {family} in {path}")
    if path.parent.name.startswith("quark-pair-"):
        copies = 6 if path.parent.name == "quark-pair-reference" else 1
        spins = 1 if path.name.endswith("averaged.csv") else int(entry["spin_slots"])
        if count != 4*spins*copies:
            raise ValueError(f"Incomplete four-quark comparison for {family} in {path}")
        if copies == 6:
            required = {(s, c) for s in ("ew", "mixed", "qcd") for c in ("1", "8")}
            if len({key[:3] for key in grids}) != 4 or {key[3:] for key in grids} != required:
                raise ValueError(f"Missing color or coupling coefficient for {family} in {path}")
    if path.parent.name.startswith("pair-gluon-"):
        points = 2 if path.parent.name.endswith("reference") else 4
        spins = 1 if path.name.endswith("averaged.csv") else int(entry["spin_slots"])
        if count != points*spins:
            raise ValueError(f"Incomplete gluon comparison for {family} in {path}")
    if path.parent.name.startswith(("neutral-pair-", "exchange-pair-", "leptonic-current-",
                                      "charged-pair-full-", "elastic-pair-")):
        spins = 1 if path.name.endswith("averaged.csv") else int(entry["spin_slots"])
        if count != 4*spins:
            raise ValueError(f"Incomplete fermion pair comparison for {family} in {path}")
    if path.parent.name.startswith("closed-hhhh-") and (family != "h h h h" or count != 12):
        raise ValueError(f"Expected 12 four-Higgs samples in {path}")
    if not count:
        raise ValueError(f"No reference data for {family} in {path}")
    if any(len(slots) != int(entry["spin_slots"]) for slots in grids.values()):
        raise ValueError(f"Missing spin rows for {family} in {path}")


def evidence(name, entry):
    api, sample = entry["virtual_scope"], entry["external_scope"]
    if api not in VIRTUAL or sample not in EXTERNAL:
        raise ValueError(f"Review the scopes of {name}")
    if (entry["sector"] == "control") != (api == "color-control"):
        raise ValueError(f"Inconsistent color exclusion for {name}")
    if (sample == "-") != (entry["feynman"] == entry["madloop"] == "-"):
        raise ValueError(f"Inconsistent independent evidence for {name}")
    if sample.startswith("model-") and sample != "model-subset":
        if api not in {"renormalized-EW", "renormalized-QCD", "gluon+EW", "loop-induced"} or "-" in (entry["feynman"], entry["madloop"]):
            raise ValueError(f"Check external tests for {name}")
    if api in ("assignments", "color-control") and any(entry[k] != "-" for k in PATHS[:3]):
        raise ValueError(f"Review new implementation for {name}")
    if (api == "loop-induced") != (sample == "model-loop") or (
            api == "loop-induced" and entry["role"] != "no-tree"):
        raise ValueError(f"Review induced channel {name}")
    if (api in {"gluon+EW", "renormalized-QCD"}) != sample.startswith("model-QCD"):
        raise ValueError(f"Check gluon and EW scope for {name}")
    if api in {"renormalized-EW", "renormalized-QCD", "gluon+EW", "loop-induced"} and "-" in (
            entry["symbolic_source"], entry["numerical_source"]):
        raise ValueError(f"Missing virtual source for {name}")
    # A complete spin grid at one coupling order can hide a missing
    # second grid. Require the independently generated comparisons too.
    refs = {Path(p) for p in entry["feynman"].split(",")}
    samples = {Path(p) for p in entry["madloop"].split(",")}
    for ref in refs:
        group = ref.parent.name
        if group not in {"neutral-charged-reference", "charged-current-boson-reference",
                         "gluon-quark-reference", "charged-boson-reference",
                         "four-gluon-reference"}:
            continue
        if ref.parent / "circular.csv" not in refs or ref.parent / "reference.csv" not in refs:
            raise ValueError(f"Missing signed spin basis for {name}")
        base = group[:-len("-reference")]
        external = ref.parent.with_name(("gluon-elastic" if base == "four-gluon" else base)
                                        + "-madloop")
        orders = ("",) if base in {"four-gluon", "charged-boson"} else (
            ("ew-", "qcd-") if api == "gluon+EW" else ("ew-",))
        required = {external / (order + grid + ".csv") for order in orders
                    for grid in ("helicity", "averaged")}
        if base == "four-gluon":
            required.add(external / "zero-born.csv")
        if not required <= samples:
            raise ValueError(f"Missing MadLoop grids for {name}: {sorted(required - samples)}")
    for column in PATHS:
        if entry[column] == "-":
            continue
        for item in entry[column].split(","):
            path = Path(item)
            if (path.is_absolute() or ".." in path.parts or not path.parts
                    or path.parts[0] not in {"csource", "tests"} or "results" in path.parts):
                raise ValueError(f"Expected a durable project path in {name} {column}")
            path = ROOT / path
            if not path.is_file() or not path.stat().st_size:
                raise ValueError(f"Missing {column} for {name} at {item}")
            if column in {"madloop", "feynman"} and path.suffix == ".csv":
                check_samples(path, name, entry)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inventory", type=Path)
    directory = parser.parse_args().inventory
    families = index(directory / "families.tsv", inventory=True)
    ledger = index(HERE / "four-point.tsv")
    if not families or families.keys() != ledger.keys():
        raise ValueError(f"Unmatched families {sorted(families.keys() ^ ledger.keys())}")
    crossings = defaultdict(Counter)
    seen = set()
    for row in records(directory / "crossings.tsv"):
        name = row["family"]
        if len(name.split()) != 4:
            continue
        key = name, row["incoming_indices"]
        if name not in families or key in seen:
            raise ValueError(f"Invalid or duplicate crossing {key}")
        crossings[name][row["kinematics"]] += 1
        seen.add(key)
    for name, entry in ledger.items():
        raw = families[name]
        expected = dict(role=raw["role"], sector=sector(name), products=raw["amputated"],
                        proper=raw["proper"], spin_slots=raw["spin_slots"],
                        decays=raw["open_decays"], scatterings=raw["open_scatterings"])
        counts = crossings[name]
        if (int(entry["decays"]) != counts["decay"] or counts["decay"] != counts["fusion"]
                or int(entry["scatterings"]) != counts["scattering"] or not counts):
            raise ValueError(f"Review crossings for {name}")
        for field, value in expected.items():
            if entry[field] != value:
                raise ValueError(f"{name} needs {field} = {value}")
        if (entry["role"] == "one-adjoint") != (entry["sector"] == "control"):
            raise ValueError(f"Color control disagrees with inventory for {name}")
        evidence(name, entry)

    physical = [r for r in ledger.values() if r["sector"] != "control"]
    print(f"{len(ledger)} four-point families, {len(physical)} candidates, "
          f"{len(ledger)-len(physical)} color controls")
    print(", ".join(f"{sum(int(r[k]) for r in physical)} {k}" for k in
                    ("products", "proper", "spin_slots", "decays", "scatterings")))
    for column in ("sector", "role", "virtual_scope", "external_scope"):
        counts = Counter(r[column] for r in physical)
        print(column, ", ".join(f"{n} {k if k != '-' else 'unlisted'}"
                                for k, n in sorted(counts.items())))
    print("Evidence ledger only. No physics tests replayed.")


if __name__ == "__main__":
    main()
