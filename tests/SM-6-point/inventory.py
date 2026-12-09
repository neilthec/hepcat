#!/usr/bin/env python3
"""List every model-1 SM six-point tree family and each labeled A/G helicity.

Run from the checkout with:
  python3 tests/SM-6-point/inventory.py --output tests/results/sm-six-point/inventory.tsv

A family is an unordered multiset of explicit particle species in the all-incoming
convention, for model 1's diagonal flavor mixing and massless neutrinos.
The first two listed legs are incoming for numerical export. All
four remaining legs must be crossed, including the massless helicities. Charge
conjugation, generation substitutions and parity do not identify families.
Every labeled helicity is included for the external polarization sums. The
tree_supported field records elementary vertex connectivity only.
"""

import argparse
import csv
import hashlib
import itertools
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SECTORS = (
    "PureHiggs", "MassiveElectroweak", "ElectroweakPhoton", "PureGluon",
    "TwoFermionHiggs", "TwoFermionElectroweak", "TwoFermionQCD",
    "FourFermionHiggs", "FourFermionElectroweak", "FourFermionPhoton", "FourFermionGluon",
    "SixLeptons", "FourLeptonsTwoQuarks", "TwoLeptonsFourQuarks", "SixQuarks",
)
FIELDS = ("sector", "family", "helicity", "legs", "tree_supported")


def read_particles(path):
    anti, spin2, color = {}, {}, {}
    for line in path.read_text().splitlines():
        fields = [v.strip() for v in line.split("|")]
        if len(fields) > 7 and fields[4].isdigit():
            p, a = fields[1:3]
            anti.update({p: a, a: p})
            for name in (p, a):
                spin2[name] = int(fields[4])
                color[name] = abs(int(fields[7]))
    if not anti:
        raise ValueError("No particles in {}".format(path))
    return anti, spin2, color


def read_vertices(path, allowed):
    vertices = set()
    for line in path.read_text().splitlines():
        fields = [v.strip() for v in line.split("|")]
        if len(fields) < 6:
            continue
        legs = tuple(sorted(v for v in fields[:4] if v))
        if legs and all(p in allowed for p in legs) and all(fields[4:6]) and "0" not in fields[4:6]:
            if len(legs) not in (3, 4):
                raise ValueError("Expected a cubic or quartic vertex: {}".format(legs))
            vertices.add(legs)
    if not vertices:
        raise ValueError("No physical vertices in {}".format(path))
    return vertices


def tree_signatures(vertices, anti, count):
    """Peel one elementary end vertex. This generates stars as well as chains."""
    ends = defaultdict(set)
    trees = defaultdict(set)
    for vertex in vertices:
        trees[len(vertex)].add(vertex)
        for p in set(vertex):
            i = vertex.index(p)
            ends[p].add(vertex[:i] + vertex[i + 1:])
    for size in range(3, count):
        for root in trees[size]:
            for p in set(root):
                i = root.index(p)
                other = root[:i] + root[i + 1:]
                for leaves in ends[anti[p]]:
                    n = len(other) + len(leaves)
                    if n <= count:
                        trees[n].add(tuple(sorted(other + leaves)))
    return trees[count]


def species(p):
    return p.split(".")[0] if p in {"A.+", "A.-", "G.+", "G.-"} else p


def sector(legs, spin2, color):
    fermions = [p for p in legs if spin2[p] % 2]
    n = len(fermions)
    if n == 6:
        quarks = sum(color[p] == 3 for p in fermions)
        return {0: "SixLeptons", 2: "FourLeptonsTwoQuarks",
                4: "TwoLeptonsFourQuarks", 6: "SixQuarks"}[quarks]
    if n == 4:
        for name, label in (("G", "FourFermionGluon"), ("A", "FourFermionPhoton"), ("h", "FourFermionHiggs")):
            if name in legs:
                return label
        return "FourFermionElectroweak"
    if n == 2:
        if "G" in legs:
            return "TwoFermionQCD"
        return "TwoFermionHiggs" if "h" in legs else "TwoFermionElectroweak"
    if n != 0:
        raise ValueError("Odd fermion count: {}".format(legs))
    if set(legs) == {"h"}:
        return "PureHiggs"
    if set(legs) == {"G"}:
        return "PureGluon"
    return "ElectroweakPhoton" if "A" in legs else "MassiveElectroweak"


def crossing(legs, anti, spin2):
    """Prefer an initial fermion-antifermion pair, then other fermion pairs."""
    rank = {p: i for i, p in enumerate(anti)}
    ordered = sorted(legs, key=rank.__getitem__)

    def priority(pair):
        a, b = (ordered[i] for i in pair)
        if spin2[a] % 2 and spin2[b] % 2:
            return 0 if anti[a] == b else 1
        if a == b and a in ("A", "G"):
            return 2
        return 3 if anti[a] == b else 4

    initial = min(itertools.combinations(range(len(ordered)), 2), key=priority)
    return tuple(ordered[i] for i in initial) + tuple(p for i, p in enumerate(ordered) if i not in initial)


def inventory(root, count=6):
    models = root / "models"
    anti, spin2, color = read_particles(models / "prtcls1.mdl")
    trees = tree_signatures(read_vertices(models / "amps1.mdl", anti), anti, count)
    families = {tuple(sorted(species(p) for p in tree)) for tree in trees}
    anti = {species(p): species(a) for p, a in anti.items()}
    spin2 = {species(p): v for p, v in spin2.items()}
    color = {species(p): v for p, v in color.items()}
    seen = set()
    groups = sorted((SECTORS.index(sector(f, spin2, color)), f) for f in families)
    for sector_index, family in groups:
        family_id = "sm{}f_".format(count) + hashlib.sha256("|".join(family).encode()).hexdigest()[:12]
        if family_id in seen:
            raise ValueError("Family ID collision: " + family_id)
        seen.add(family_id)
        legs = crossing(family, anti, spin2)
        vector_count = sum(p in {"A", "G"} for p in legs)
        for helicities in itertools.product("+-", repeat=vector_count):
            signs = iter(helicities)
            fixed = tuple(p + "." + next(signs) if p in {"A", "G"} else p for p in legs)
            yield (SECTORS[sector_index], family_id, "".join(helicities) or "none",
                   ",".join(fixed), int(tuple(sorted(fixed)) in trees))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    families, labels = Counter(), Counter()
    last_family = None
    with args.output.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for row in inventory(args.root):
            scope, family = row[:2]
            if family != last_family:
                families[scope] += 1
                last_family = family
            labels[scope] += 1
            writer.writerow(row)
    print("Sector\tFamilies\tLabeled helicities")
    for name in SECTORS:
        print("{}\t{}\t{}".format(name, families[name], labels[name]))
    print("Total\t{}\t{}".format(sum(families.values()), sum(labels.values())))


if __name__ == "__main__":
    main()
