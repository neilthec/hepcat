#!/usr/bin/env python3
"""Select 100 SM nine-point processes without consulting an amplitude table.

From the repository root:
    python3 tests/SM-9-point/sample.py --output tests/results/sm-nine/plan

Every allowed 3 x 8 partition is checked by particle content alone. No
eight-point side may belong to the earlier sample or the additional
exclusions below, even after crossing, conjugation or generation changes.
This selection test is separate from the restriction of *construction*
to the three-point amplitudes and hhhh. Only the latter rules out using
other lower amplitudes, e.g. on a 4 x 7 or 5 x 6 partition.

As in SM-8-point, list all momenta as incoming and cross legs 3 onward
for numerical tests. Include every labeled photon and gluon helicity.
The sample probes the breadth of the theory, not average performance.
"""
import argparse
import hashlib
import importlib.util
import itertools
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("eight", ROOT / "tests/SM-8-point/sample.py")
eight = importlib.util.module_from_spec(spec)
spec.loader.exec_module(eight)
sm = eight.sm
species_key = eight.species_key
parents = eight.parents
cubic_pairs = eight.cubic_pairs

# In addition to the 100 eight-point cases, exclude the particle contents
# of the QED catalog, separate vector/Higgs and mixed-radiation checks,
# and pure gluon and pure Higgs parents. An exclusion does not assert
# that a complete eight-point calculation exists for that family.
EXTRA_EXCLUSIONS = (
    "e E A A A A A A", "e E e E A A A A", "e E e E e E A A", "e E e E e E e E",
    "Z Z h h h h h h", "W+ W- h h h h h h", "u D W- Z A G G G",
    "G G G G G G G G", "h h h h h h h h",
)


def relabelings(anti):
    """Permute generations together within doublets, and allow global conjugation."""
    for leptons in itertools.permutations(("ne", "nm", "nl")):
        for quarks in itertools.permutations("uct"):
            mapping = dict(zip(("ne", "nm", "nl"), leptons))
            mapping.update((p[1:], mapping[p][1:]) for p in ("ne", "nm", "nl"))
            mapping.update(zip("uct", quarks))
            down = dict(zip("uct", "dsb"))
            mapping.update((down[p], down[mapping[p]]) for p in "uct")
            mapping.update({anti[p]: anti[q] for p, q in mapping.items()})
            renamed = {p: mapping.get(p, p) for p in anti}
            yield renamed
            yield {p: anti[q] for p, q in renamed.items()}


def orbit(legs, maps):
    return {tuple(sorted(mapping[p] for p in legs)) for mapping in maps}


def known_parents(anti):
    candidates = [text for group in eight.FAMILIES.values() for text in group]
    maps = list(relabelings(anti))
    return set().union(*(orbit(s.split(), maps) for s in candidates + list(EXTRA_EXCLUSIONS)))


def sector(legs, spin, color):
    fermions = [p for p in legs if spin[p] % 2]
    if len(fermions) == 8:
        return eight.EIGHT[sum(color[p] == 3 for p in fermions) // 2]
    return sm.sector(legs, spin, color)


# Fix the sample and crossing before any comparisons. Include flavor-changing
# charged currents, neutral currents, identical particles and several gluons.
# Most rows use only a few massive vectors or colored legs to make every
# helicity comparison feasible. Row 100 admits a pure QCD contribution.
FAMILIES = {
    "MassiveElectroweak": [
        "Z Z W+ W- Z h h h h",
    ],
    "ElectroweakPhoton": [
        "A A W+ W- h h h h h",
    ],
    "TwoFermionHiggs": [
        "ne Ne Z Z h h h h h", "Nl l W+ A h h h h h",
        "b B A A h h h h h",
    ],
    "TwoFermionElectroweak": [
        "A A nm Nm A A W+ W- Z",
    ],
    "TwoFermionQCD": [
        "G b B A A h h h h", "G G b B A h h h h",
    ],
    "FourFermionHiggs": [
        "ne Ne nm Nm h h h h h", "ne ne Ne Ne Z h h h h",
        "nl Nl nm Nm Z Z h h h", "ne E W- nm Nm h h h h",
        "ne Ne s S h h h h h", "nm Nm b B W+ W- h h h",
    ],
    "FourFermionElectroweak": [
        "nm Nm nl Nl Z Z Z Z Z",
    ],
    "FourFermionPhoton": [
        "ne Ne nl Nl A W+ W- h h", "e E nm Nm A A h h h",
        "ne Ne b B A A A h h", "ne E W- ne Ne A A h h",
        "A b B nm Nm Z A h h",
    ],
    "FourFermionGluon": [
        "G c C ne Ne h h h h", "G s S nm Nm A A h h",
        "G G t T nl Nl h h h", "G G b B G ne Ne h h",
        "d D b B A G h h h", "G G C s t B h h h",
    ],
    "SixLeptons": [
        "ne Ne nm Nm nl Nl h h h", "ne ne Ne Ne ne Ne h h h",
        "ne Ne nm Nm nl Nl Z h h", "nm Nm ne Ne nl Nl W+ W- h",
        "ne Ne nm Nm nl Nl W+ W- A", "m M ne Ne nl Nl A A A",
        "A m M ne Ne nl Nl A Z", "nm Nm nl Nl ne E W- h h",
        "Ne e nm M nl Nl Z h h", "e E l L nm Nm A h h",
        "A l Nl W+ nm Nm nm Nm h", "e E m M l L A A A",
    ],
    "FourLeptonsTwoQuarks": [
        "u U nm Nm nl Nl A h h", "ne Ne nm Nm d D A A h",
        "b B ne Ne ne Ne h h h", "ne Ne nm Nm s S G h h",
        "G u U ne Ne nm Nm A h", "A G b B ne Ne nl Nl A",
        "G G B b nm Nm nl Nl A", "G G c C G ne Ne nm Nm",
        "G G B b ne Ne nm Nm h", "G b B ne Ne nm Nm Z h",
        "A G m M c C nl Nl h", "t B ne Ne nm Nm W- h h",
    ],
    "TwoLeptonsFourQuarks": [
        "ne Ne C s t B h h h", "nl Nl U d c S Z h h",
        "A A ne Ne d D b B h", "u U ne Ne s S A G h",
        "G G b B c C ne Ne h", "nm Nm u D T b Z G G",
        "nl Nl c C c C G h h", "G d D b B ne Ne W+ W-",
    ],
    "SixQuarks": [
        "c C U d t B A A h", "t B U d c C A Z h",
        "c C U d t B G A A",
    ],
    "EightLeptons": [
        "ne Ne ne Ne nm Nm nl Nl h", "nm nm Nm Nm nm Nm nl Nl h",
        "ne Ne ne Ne nl Nl nl Nl h", "ne ne Ne Ne ne Ne ne Ne h",
        "ne Ne ne Ne nm Nm nl Nl Z", "ne Ne nm Nm Nl l ne E h",
        "e E ne Ne nm Nm nl Nl A", "l L nm Nm nm Nm ne Ne A",
        "ne Ne nm Nm nl Nl ne E W-", "Nm m ne Ne ne Ne nl Nl W+",
        "ne E nl L Nm m ne Ne W-", "m M e E nl Nl nl Nl h",
        "e E ne Ne nm Nm nl Nl Z",
    ],
    "SixLeptonsTwoQuarks": [
        "ne Ne nm Nm nl Nl b B A", "G u U ne Ne nm Nm nl Nl",
        "ne Ne ne Ne nm Nm b B G", "nm Nm nl Nl ne Ne c C h",
        "Ne e nm Nm nl Nl t B h", "nl Nl ne Ne Nm m u D A",
        "G t B Ne e nm Nm nl Nl", "ne Ne nm Nm nl Nl c S W-",
        "G c S Nl l ne Ne nl Nl", "Ne e nl Nl nm Nm u D Z",
    ],
    "FourLeptonsFourQuarks": [
        "ne Ne nl Nl U d t B h", "nm Nm nl Nl c S T b A",
        "G t B U d ne Ne nm Nm", "ne Ne nm Nm d D b B h",
        "ne Ne nl Nl t T b B h", "u U u U ne Ne nm Nm h",
        "u U c C nl Nl nl Nl A", "ne Ne m M c C b B G",
    ],
    "TwoLeptonsSixQuarks": [
        "Ne e t B t B C s h", "ne Ne b B c C d D h",
        "ne Ne t T c C u U A", "nm Nm b B d D C s W+",
        "G t B t B C s Nm m",
    ],
    "EightQuarks": [
        "c C b B U d t B A", "b B d D u D C s Z",
        "c C d D s S b B G",
    ],
}


def select(root, families=FAMILIES):
    models = root / "models"
    raw, spin, color = sm.read_particles(models / "prtcls1.mdl")
    vertices = sm.read_vertices(models / "amps1.mdl", raw)
    if sum(len(v) == 3 for v in vertices) != 71 or {v for v in vertices if len(v) != 3} != {("h",) * 4}:
        raise ValueError("Expected the 71 SM cubics and hhhh")
    anti = {sm.species(p): sm.species(q) for p, q in raw.items()}
    spin = {sm.species(p): s for p, s in spin.items()}
    color = {sm.species(p): c for p, c in color.items()}
    active = set().union(*(species_key(v) for v in vertices))
    maps = list(relabelings(anti))
    blocked = known_parents(anti)
    pairs = cubic_pairs(vertices, raw)
    reachable = sm.tree_signatures({species_key(v) for v in vertices}, anti, 8)
    trees = sm.tree_signatures(vertices, raw, 9)
    expected = (set(sm.SECTORS) - {"PureHiggs", "PureGluon"}) | set(eight.EIGHT)
    if set(families) != expected or not all(families.values()):
        raise ValueError("Expected a sample in every eligible SM sector")

    seen, species = set(), set()
    rows, inventory, cuts = [], [], []
    for category, examples in families.items():
        for text in examples:
            legs = text.split()
            if len(legs) != 9 or set(legs) - active or sector(legs, spin, color) != category:
                raise ValueError("Wrong particle names or sector for " + text)
            key = species_key(legs)
            if key in seen:
                raise ValueError("Duplicate or relabeled family " + text)
            seen.update(orbit(legs, maps))
            species.update(legs)
            index = len(rows) + 1
            family = "sm9f_" + hashlib.sha256("|".join(key).encode()).hexdigest()[:12]
            signatures = list(parents(legs, pairs))
            if not any(parent in reachable for _, _, _, parent in signatures):
                raise ValueError("No connected eight-point factor for " + text)
            for i, j, exchanged, parent in signatures:
                if parent in blocked:
                    raise ValueError(f"{text} can use the excluded eight-point family {parent}")
                cuts.append((index, i+1, j+1, exchanged, ",".join(parent), int(parent in reachable)))
            n = sum(p in ("A", "G") for p in legs)
            rows.append((index, category, family, text, 2**n))
            for state in range(2**n):
                signs = "".join("-" if state & (1 << j) else "+" for j in range(n))
                it = iter(signs)
                labels = [p + "." + next(it) if p in ("A", "G") else p for p in legs]
                if tuple(sorted(labels)) not in trees:
                    raise ValueError(f"No elementary tree for {labels}")
                inventory.append((category, family, signs or "none", ",".join(labels), 1))

    if len(rows) != 100 or len({r[2] for r in rows}) != 100 or species != active:
        raise ValueError("Need 100 distinct families covering every interacting species")
    return rows, inventory, cuts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, required=True, help="new directory for the three TSV files")
    args = parser.parse_args()
    rows, states, cuts = select(args.root)
    args.output.mkdir(exist_ok=False, parents=True)
    write = eight.seven.write
    write(args.output / "sample.tsv", ("index", "sector", "family", "legs", "states"), rows)
    write(args.output / "inventory.tsv", sm.FIELDS, states)
    write(args.output / "parents.tsv", ("index", "i", "j", "crossed_leg", "eight_legs", "connected"), cuts)
    print(f"{len(rows)} families, {len(states)} helicity assignments, "
          f"{sum(t[-1] for t in cuts)} connected cubic partitions")
