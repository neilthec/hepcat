#!/usr/bin/env python3
"""Select the original 100 seven-point SM families or the full tree inventory.

Run from the repository root with
  python3 tests/SM-7-point/sample.py --output tests/results/sm-seven/sample.tsv --inventory tests/results/sm-seven/inventory.tsv

Add --all to keep the first 100 family indices and crossings and append the
remaining families in model inventory order. Use seed 7121500 + family index
for every helicity of a family. In --all mode, states within each family are
in the C++ driver's order, with the first A/G in bit zero.

The sample is a coverage test. It is deliberately not a random sample for
estimating the cost of the full seven-point catalog. The first two particles
are incoming in the numerical comparison. The remaining five are written in
the all-incoming convention, so cross each to obtain the final state.

The family table gives the number of labeled photon and gluon helicities
in states. The optional inventory lists each assignment, even when it can
vanish. Its tree_supported flag checks connectivity using the constructive
vertices in model 1. It makes no prediction about numerical agreement.
"""
import argparse
import csv
import importlib.util
import itertools
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("sm_inventory", ROOT / "tests/SM-6-point/inventory.py")
sm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sm)
SEED_BASE = 7121500

# Pin particle content and crossing before measuring the amplitudes. Include
# all three generations, annihilation and scattering, identical fermions,
# charged and neutral currents, and mixed strong and electroweak radiation.
# Most rows have at most two labeled A/G legs so the full helicity sums stay
# manageable. The pure-gluon row tests the full seven-vector sum.
FAMILIES = {
    "PureHiggs": ["h h h h h h h"],
    "MassiveElectroweak": [
        "Z Z h h h h h", "W+ W- Z h h h h", "Z Z W+ W- h h h", "W+ W- W+ W- h h h",
    ],
    "ElectroweakPhoton": [
        "W+ W- A h h h h", "A Z W+ W- h h h", "A A W+ W- h h h", "A W+ W- Z Z h h",
    ],
    "PureGluon": ["G G G G G G G"],
    "TwoFermionHiggs": [
        "e E h h h h h", "m M Z Z h h h", "ne Ne Z h h h h", "l Nl W+ h h h h",
        "t T W+ W- h h h", "u D W- Z h h h", "A b B A h h h", "t B W- A h h h",
    ],
    "TwoFermionElectroweak": [
        "e E A A A A A", "m M Z Z Z Z Z", "ne Ne Z Z Z Z Z", "u U A A Z Z Z",
        "c S W- Z Z Z Z", "W+ W- nm Nm Z Z Z", "l Nl W+ A Z Z Z", "A Z b B Z Z Z",
    ],
    "TwoFermionQCD": [
        "G G u U A A A", "G G b B h h h", "G c C Z h h h", "s S G A Z h h",
        "G G t T Z h h", "d U G W+ h h h", "G u U G Z Z h", "G G d D G h h",
    ],
    "FourFermionHiggs": [
        "ne Ne nm Nm h h h", "e E nl Nl Z h h", "l l L L h h h", "m Nm ne E Z h h",
        "u U c C h h h", "d D t T Z h h", "b t B T h h h", "ne Ne u D W- h h",
    ],
    "FourFermionElectroweak": [
        "ne Ne nm Nm Z Z Z", "e E m M Z Z Z", "ne Ne nl Nl Z W+ W-", "ne e Ne E Z Z Z",
        "ne Ne t T Z Z Z", "c C nm Nm W+ W- Z", "u D Ne e Z Z Z", "d D s S Z Z Z",
    ],
    "FourFermionPhoton": [
        "e E e E A A A", "ne Ne m M A A Z", "e E nl Nl A h h", "A e E m M Z h",
        "nm Nm u U A A h", "b B ne Ne A Z h", "A u D Ne e Z h", "s S t T A h h",
    ],
    "FourFermionGluon": [
        "G u U e E h h", "ne Ne c C G Z h", "G G s S nm Nm h", "G t T nl Nl A h",
        "u U c C G h h", "b B d D G A h", "G G u D C s h", "c c C C G h h",
    ],
    "SixLeptons": [
        "ne Ne nm Nm nl Nl Z", "ne Ne nm Nm nl Nl h", "ne ne Ne Ne nl Nl Z",
        "e E nm Nm nl Nl A", "ne Ne m M l L h", "ne Ne e E e E A",
        "e E m M l L A", "ne Ne nm Nm l Nl W+", "ne Nm e E Ne m W+",
    ],
    "FourLeptonsTwoQuarks": [
        "ne Ne nm Nm u U h", "ne Ne nl Nl b B Z", "ne Ne e E c C G", "e E nm Nm s S A",
        "u U m M l L h", "G b B nm Nm nl Nl", "d U ne Ne nl Nl W+", "ne Ne m Nm t B Z",
        "e e E E d D h",
    ],
    "TwoLeptonsFourQuarks": [
        "ne Ne u U d D A", "nm Nm c C s S Z", "nl Nl b B t T h", "ne Ne d D s S G",
        "u U e E t T h", "c S nm Nm d D W-", "m Nm u D b B h", "b b B B ne Ne h",
    ],
    "SixQuarks": [
        "u U d D c C h", "b B s S d D A", "t T c C u U Z", "u U s S b B G",
        "u D d U t T h", "c S t T d D W-", "b b B B s S h", "u U u U c C A",
    ],
}


def select(root, *, all_families=False):
    """Check species, sectors and labeled helicity support against model 1."""
    known = {}
    for sector, family, _, legs, supported in sm.inventory(root, 7):
        labels = legs.split(",")
        bare = tuple(map(sm.species, labels))
        key = tuple(sorted(bare))
        if key not in known:
            known[key] = (sector, family, " ".join(bare), set())
        if supported:
            known[key][3].add(tuple(sorted(labels)))

    if set(FAMILIES) != set(sm.SECTORS):
        raise ValueError("Missing SM sector")
    requests = [(sector, text) for sector in sm.SECTORS for text in FAMILIES[sector]]
    if len(requests) != 100:
        raise ValueError("Expected 100 distinct sample families")
    if all_families:
        pinned = {tuple(sorted(text.split())) for _, text in requests}
        requests.extend((sector, text) for key, (sector, _, text, _) in known.items()
                        if key not in pinned)

    seen = set()
    rows, inventory = [], []
    for sector, text in requests:
        legs = text.split()
        key = tuple(sorted(legs))
        if key not in known or known[key][0] != sector:
            raise ValueError("Missing or misclassified family " + text)
        _, family, _, support = known[key]
        if family in seen or not support:
            raise ValueError("Duplicate or disconnected family " + text)
        seen.add(family)
        count = sum(p in ("A", "G") for p in legs)
        rows.append((len(rows) + 1, sector, family, text, 2**count))
        for signs in itertools.product("+-", repeat=count):
            if all_families:
                signs = signs[::-1]  # First A/G changes fastest in construct.cpp.
            helicity = iter(signs)
            fixed = [p + "." + next(helicity) if p in ("A", "G") else p for p in legs]
            inventory.append((sector, family, "".join(signs) or "none",
                              ",".join(fixed), int(tuple(sorted(fixed)) in support)))
    return rows, inventory


def write(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--inventory", type=Path)
    parser.add_argument("--all", action="store_true", help="include every seven-point SM tree family")
    options = parser.parse_args()
    if options.inventory and options.output.resolve() == options.inventory.resolve():
        parser.error("Choose distinct family and inventory output paths")
    selected, labeled = select(options.root, all_families=options.all)
    write(options.output, ("index", "sector", "family", "legs", "states"), selected)
    if options.inventory:
        write(options.inventory, sm.FIELDS, labeled)
    print(f"{len(selected)} SM seven-point families, {len(labeled)} labeled helicity assignments")
    if options.all:
        print(f"Family seeds {SEED_BASE + 1} through {SEED_BASE + len(selected)}")
