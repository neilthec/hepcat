#!/usr/bin/env python3
"""SM eight-point tests deliberately disjoint from the known seven-point amplitudes."""
import argparse
import csv
import hashlib
import importlib.util
import itertools
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("seven", ROOT / "tests/SM-7-point/sample.py")
seven = importlib.util.module_from_spec(spec)
spec.loader.exec_module(seven)
sm = seven.sm
EIGHT = ("EightLeptons", "SixLeptonsTwoQuarks", "FourLeptonsFourQuarks",
         "TwoLeptonsSixQuarks", "EightQuarks")


def species_key(legs):
    return tuple(sorted(sm.species(p) for p in legs))


def known_parents(anti):
    """Exclude any use of known seven-point families, even after relabeling."""
    known = [text.split() for group in seven.FAMILIES.values() for text in group]
    # The additional WW example and all three QED entries in models 4 and 5.
    known.extend(s.split() for s in ("W+ W- h h h h h", "e E A A A A A",
                                      "e E e E A A A", "e E e E e E A"))
    blocked = set()
    for leptons in itertools.permutations("eml"):
        for quarks in itertools.permutations(range(3)):
            mapping = dict(zip("eml", leptons))
            mapping.update(("n" + a, "n" + b) for a, b in zip("eml", leptons))
            for kind in ("uct", "dsb"):
                mapping.update((p, kind[i]) for p, i in zip(kind, quarks))
            mapping.update({anti[p]: anti[q] for p, q in mapping.items()})
            for family in known:
                image = [mapping.get(x, x) for x in family]
                blocked.add(species_key(image))
                blocked.add(species_key(anti[x] for x in image))
    return blocked


def cubic_pairs(vertices, anti):
    """Join an external pair to a cubic. The other side sees the crossed leg."""
    pairs = defaultdict(set)
    for vertex in vertices:
        if len(vertex) == 3:
            for i, p in enumerate(vertex):
                pairs[species_key(vertex[:i] + vertex[i+1:])].add(sm.species(anti[p]))
    return pairs


def parents(legs, pairs):
    for i, j in itertools.combinations(range(len(legs)), 2):
        rest = [p for k, p in enumerate(legs) if k != i and k != j]
        for p in sorted(pairs.get(species_key((legs[i], legs[j])), ())):
            yield i, j, p, species_key(rest + [p])


def sector(legs, spin2, color):
    if all(spin2[p] % 2 for p in legs):
        return EIGHT[sum(color[p] == 3 for p in legs) // 2]
    return sm.sector(legs, spin2, color)


# Fixed before construction. Keep distinct generation structures and crossings,
# including massive neutral bosons, radiation and four fermion lines.
FAMILIES = {
    "MassiveElectroweak": [
        "Z Z Z Z Z Z h h",
    ],
    "ElectroweakPhoton": [
        "A A A A W+ W- h h",
    ],
    "TwoFermionHiggs": [
        "c C A h h h h h", "nm Nm Z Z Z Z h h", "b B A Z h h h h",
        "A l L A h h h h", "m M A Z h h h h", "b B Z Z Z h h h",
    ],
    "TwoFermionElectroweak": [
        "e E A A A A Z Z", "d D A A A Z Z Z",
    ],
    "TwoFermionQCD": [
        "G s S h h h h h", "t T A G h h h h", "G G c C h h h h",
        "d D Z Z G h h h", "c C A G G h h h", "G G s S A A h h",
        "G G t T G h h h",
    ],
    "FourFermionHiggs": [
        "U d t B h h h h", "nm M Z Z U d h h", "ne Ne Z Z e E h h",
        "nl Nl Z Z b B h h", "d D s S h h h h", "d D t T h h h h",
        "ne Ne Z Z W+ Nl l h",
    ],
    "FourFermionElectroweak": [
        "ne E Z Z Z Z Nl l", "ne E Z Z W- W- nl L",
    ],
    "FourFermionPhoton": [
        "ne E A Nl l h h h", "ne E A A Nl l h h", "ne E A A A Nl l h",
        "ne E A A Z Nl l h", "nm M A Z Z Nl l h", "nm M A A C s h h",
        "ne Ne A e E h h h",
    ],
    "FourFermionGluon": [
        "nl L A G C s h h", "nm M Z G U d h h", "Nl l G G t B h h",
        "nm Nm G s S h h h", "C s A G t B h h", "u D Z G C s h h",
        "Ne e Z G G u D h", "e E G d D h h h",
    ],
    "SixLeptons": [
        "nl Nl A Ne e nm M h", "ne Ne A Z Nm m nl L", "nl Nl A A ne E Nm m",
        "ne E W- nm M Nl l h", "ne Ne Z nm Nm l L h", "nm Nm A nl Nl l L h",
        "Ne e A W+ nm M Nl l", "ne Ne ne Ne nm Nm h h", "e E m M l L h h",
    ],
    "FourLeptonsTwoQuarks": [
        "ne Ne A A nl L C s", "nm Nm G nl L T b h", "m M nl L C s h h",
        "ne Ne A G nl L C s", "Ne e W+ nm M T b h", "ne Ne A Z nm Nm u U",
        "c C Z G Ne e nl L", "ne Ne e E b B h h",
    ],
    "TwoLeptonsFourQuarks": [
        "ne Ne A U d t B h", "t T Ne e u D h h", "ne Ne Z Z U d t B",
        "nl Nl G u D C s h", "nl Nl A G C s t B", "nl Nl u U t T h h",
        "e E A U d c S h", "Ne e Z W- u D c S",
    ],
    "SixQuarks": [
        "c C U d t B h h", "d D A C s t B h", "b B A A U d c S",
        "U d W- c S t B h", "c C Z G u D T b", "b B c S T b h h",
    ],
    "EightLeptons": [
        "ne E Nm Nm m m nl L", "e E ne E nm Nm Nl l", "Ne Ne e e nl nl L L",
        "ne Ne ne E nm Nm Nm m", "e E ne E Nm m l L", "e E e E Nm m nl L",
        "nm Nm nm nm Nm M Nl l",
    ],
    "SixLeptonsTwoQuarks": [
        "Ne e nm M Nl l t B", "ne Ne Nm m nl L c C", "ne E Nl Nl l l c S",
        "m M Ne e nl L u U", "ne Ne Ne e l L t B", "e E nm Nm m M c C",
    ],
    "FourLeptonsFourQuarks": [
        "Nm m nl L U d t B", "ne E nm M U d C s", "d D Nm m nl L s S",
        "e E nl Nl C s t B", "u U ne E Nl l c C", "nm nm M M U d C s",
    ],
    "TwoLeptonsSixQuarks": [
        "Nm m u D C s t B", "nm Nm U d c S t T", "c C Nl l u D t T",
        "e E u D s S T b", "ne Ne u U c C b B",
    ],
    "EightQuarks": [
        "t T U d c S b B", "u D C C s s t B", "c C u D C s t T",
        "U U d d c c S S",
    ],
}


def select(root, families=FAMILIES):
    """Check connectivity and every cubic partition using only the model species."""
    models = root / "models"
    anti, spin, color = sm.read_particles(models / "prtcls1.mdl")
    vertices = sm.read_vertices(models / "amps1.mdl", anti)
    pairs = cubic_pairs(vertices, anti)
    bare = {sm.species(k): sm.species(v) for k, v in anti.items()}
    spin = {sm.species(k): v for k, v in spin.items()}
    color = {sm.species(k): v for k, v in color.items()}
    blocked = known_parents(bare)
    reachable = sm.tree_signatures({species_key(t) for t in vertices}, bare, 7)
    trees = sm.tree_signatures(vertices, anti, 8)
    expected = (set(sm.SECTORS) - {"PureHiggs", "PureGluon"}) | set(EIGHT)
    if set(families) != expected or not all(families.values()):
        raise ValueError("Expected a sample in each eligible SM sector")

    seen, species = set(), set()
    rows, inventory, cuts = [], [], []
    for category, examples in families.items():
        for text in examples:
            legs = text.split()
            key = species_key(legs)
            if len(legs) != 8 or set(legs) - bare.keys() or sector(legs, spin, color) != category:
                raise ValueError("Wrong particle names or sector for " + text)
            if key in seen:
                raise ValueError("Duplicate family " + text)
            seen.add(key)
            species.update(legs)
            index = len(rows) + 1
            family = "sm8f_" + hashlib.sha256("|".join(key).encode()).hexdigest()[:12]
            signatures = list(parents(legs, pairs))
            if not any(parent in reachable for _, _, _, parent in signatures):
                raise ValueError("No connected seven-point factor for " + text)
            for i, j, exchanged, parent in signatures:
                if parent in blocked:
                    raise ValueError(f"{text} can use the known seven-point family {parent}")
                cuts.append((index, i+1, j+1, exchanged, ",".join(parent), int(parent in reachable)))
            n = sum(p in ("A", "G") for p in legs)
            rows.append((index, category, family, text, 2**n))
            for state in range(2**n):
                signs = "".join("-" if (state >> j) & 1 else "+" for j in range(n))
                it = iter(signs)
                labels = [p + "." + next(it) if p in ("A", "G") else p for p in legs]
                supported = int(tuple(sorted(labels)) in trees)
                if not supported:
                    raise ValueError(f"No elementary tree for {labels}")
                inventory.append((category, family, signs or "none", ",".join(labels), supported))

    if len(rows) != 100 or species != set().union(*(species_key(v) for v in vertices)):
        raise ValueError("Need 100 distinct families covering every interacting species")
    return rows, inventory, cuts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, required=True, help="new directory for the three TSV files")
    args = parser.parse_args()
    rows, states, cuts = select(args.root)
    args.output.mkdir(exist_ok=False, parents=True)
    seven.write(args.output / "sample.tsv", ("index", "sector", "family", "legs", "states"), rows)
    seven.write(args.output / "inventory.tsv", sm.FIELDS, states)
    seven.write(args.output / "parents.tsv", ("index", "i", "j", "crossed_leg", "seven_legs", "connected"), cuts)
    print(f"{len(rows)} families, {len(states)} helicity assignments, {sum(t[-1] for t in cuts)} connected cubic partitions")
