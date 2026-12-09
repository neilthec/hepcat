#!/usr/bin/env python3
"""Audit six-leg family coverage by growing rooted currents from the matched
SM Feynman model. This checks external species availability only. It neither
constructs nor validates amplitude expressions.

Run this from any directory: python3 tests/SM-6-point/inventory_check.py
"""
import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path

from inventory import ROOT, inventory, read_particles, read_vertices, species


def allocations(total, parts):
    for cuts in itertools.combinations(range(1, total), parts - 1):
        boundaries = (0,) + cuts + (total,)
        yield tuple(b - a for a, b in zip(boundaries, boundaries[1:]))


def feynman_families(root, count):
    model = root / "tests/reference-models/calchep"
    anti, _, _ = read_particles(model / "prtcls1.mdl")
    physical = tuple(anti)
    # CalcHEP's tensor auxiliaries represent four-gluon interactions. They
    # may join adjacent currents, but cannot appear as external particles.
    tensor = {p + ".t": a + ".t" for p, a in anti.items()}
    anti.update(tensor)
    vertices = read_vertices(model / "lgrng1.mdl", anti)
    currents = {n: defaultdict(set) for n in range(1, count)}
    for p in physical:
        currents[1][p].add((p,))
    for n in range(2, count):
        for vertex in vertices:
            for p in set(vertex):
                idx = vertex.index(p)
                ports = vertex[:idx] + vertex[idx + 1:]
                for sizes in allocations(n, len(ports)):
                    branches = (currents[k][q] for k, q in zip(sizes, ports))
                    for leaves in itertools.product(*branches):
                        currents[n][anti[p]].add(tuple(sorted(itertools.chain.from_iterable(leaves))))
    return {tuple(sorted((p,) + leaves)) for p in physical for leaves in currents[count - 1][anti[p]]}


def audit(root):
    prior = json.loads((root / "tests/SM-5-point/inventory.json").read_text())
    old = {tuple(c["Signature"]): c["HasDiagrams"] for c in prior["Cases"]}
    new = {tuple(sorted(legs.split(","))): bool(supported)
           for _, _, _, legs, supported in inventory(root, 5)}
    if new != old:
        raise ValueError("Five-point constructive/helicity coverage disagrees with the archived inventory")

    groups = defaultdict(set)
    ids = {}
    unique = set()
    supported = set()
    for _, family, helicity, csv_legs, has_tree in inventory(root):
        legs = tuple(csv_legs.split(","))
        bare = tuple(species(p) for p in legs)
        if len(legs) != 6 or ids.setdefault(family, bare) != bare:
            raise ValueError("Inconsistent ordered external legs within " + family)
        signs = tuple(p[-1] for p in legs if p != species(p))
        if helicity != ("".join(signs) or "none") or signs in groups[family]:
            raise ValueError("Duplicate or inconsistent helicity within " + family)
        groups[family].add(signs)
        unique.add(tuple(sorted(legs)))
        if has_tree:
            supported.add(tuple(sorted(legs)))
    for family, bare in ids.items():
        massless_vectors = sum(p in ("A", "G") for p in bare)
        if len(groups[family]) != 2 ** massless_vectors:
            raise ValueError("Missing labeled helicities in " + family)
    all_bare = {tuple(sorted(bare)) for bare in ids.values()}
    if len(all_bare) != len(ids):
        raise ValueError("Multiple family IDs describe the same particle multiset")
    reference = feynman_families(root, 6)
    if all_bare != reference:
        raise ValueError("Missing or extra species families: {} / {}".format(
            sorted(reference - all_bare)[:8], sorted(all_bare - reference)[:8]))
    print("Five-point inventory replay: {} distinct helicity multisets agree.".format(len(old)))
    print("Six-point species: {} families agree with independent Feynman tree enumeration.".format(len(ids)))
    print("Six-point helicities: {} labeled assignments, {} distinct multisets, {} with elementary trees.".format(
        sum(map(len, groups.values())), len(unique), len(supported)))
    print("Helicity multisets without an elementary tree:", sorted(unique - supported))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    audit(parser.parse_args().root)
