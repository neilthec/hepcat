"""Check the nine-point selection independently by adding a leg to eight."""
from collections import Counter, defaultdict
import itertools
from pathlib import Path
import runpy
import unittest

sample = runpy.run_path(str(Path(__file__).with_name("sample.py")))
sm = sample["sm"]
key = sample["species_key"]


class Selection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        root = sample["ROOT"]
        raw, _, _ = sm.read_particles(root / "models/prtcls1.mdl")
        cls.anti = {sm.species(p): sm.species(q) for p, q in raw.items()}
        cls.vertices = {key(v) for v in sm.read_vertices(root / "models/amps1.mdl", raw)}
        cls.rows, cls.states, cls.cuts = sample["select"](root)

    def test_parent_exclusions(self):
        known = sample["known_parents"](self.anti)
        self.assertEqual(len(known), 1207)
        self.assertIn(key("l L l L A A A A".split()), known)
        self.assertIn(key("T b W+ Z A G G G".split()), known)
        for group in sample["eight"].FAMILIES.values():
            for text in group:
                self.assertIn(key(text.split()), known)

        # Reverse the selection test. Open each leg of each excluded
        # eight-point family into the two other legs of a cubic.
        extensions = defaultdict(set)
        for v in self.vertices:
            if len(v) == 3:
                for i, port in enumerate(v):
                    extensions[self.anti[port]].add(v[:i] + v[i+1:])
        excluded = {tuple(sorted(parent[:i] + parent[i+1:] + pair))
                    for parent in known for i, p in enumerate(parent) for pair in extensions[p]}
        connected = sm.tree_signatures(self.vertices, self.anti, 9)
        self.assertEqual(len(connected), 68722)
        self.assertEqual(len(connected & excluded), 17845)
        self.assertIn(("G",) * 9, excluded)
        self.assertIn(("h",) * 9, excluded)
        picked = {key(text.split()) for _, _, _, text, _ in self.rows}
        self.assertTrue(picked <= connected - excluded)
        self.assertEqual(len(picked), 100)
        needed = [r for r in self.cuts if r[-1]]
        self.assertEqual({r[0] for r in needed}, set(range(1, 101)))
        self.assertEqual(len(needed), 1523)
        self.assertEqual(len({r[4] for r in needed}), 539)

    def test_distinct_flavor_patterns(self):
        # A second test for generation and charge equivalence, without
        # generating any permutation. Retain multiplicities in a doublet.
        def pattern(legs):
            def doublets(pairs):
                return tuple(sorted(tuple(legs.count(p) for p in (a, self.anti[a], b, self.anti[b]))
                                    for a, b in pairs))
            bosons = tuple(sorted(p for p in legs if p in {"A", "G", "W+", "W-", "Z", "h"}))
            return bosons, doublets(zip("uct", "dsb")), doublets(zip("eml", ("ne", "nm", "nl")))

        patterns = set()
        for _, _, _, text, _ in self.rows:
            legs = text.split()
            patterns.add(min(pattern(legs), pattern([self.anti[p] for p in legs])))
        self.assertEqual(len(patterns), 100)

    def test_coverage_and_helicity_order(self):
        self.assertEqual(len({r[1] for r in self.rows}), 18)
        self.assertEqual(len({p for r in self.rows for p in r[3].split()}), 30)
        self.assertEqual(Counter(r[4] for r in self.rows), {1: 42, 2: 28, 4: 18, 8: 11, 16: 1})
        self.assertEqual(len(self.states), 274)
        self.assertEqual(sum(r[-1] for r in self.states), 274)
        for _, _, family, text, count in self.rows:
            legs = text.split()
            slots = [i for i, p in enumerate(legs) if p in {"A", "G"}]
            expected = []
            for values in itertools.product("+-", repeat=len(slots)):
                fixed = legs.copy()
                for pos, sign in zip(reversed(slots), values):
                    fixed[pos] += "." + sign
                expected.append(("".join(reversed(values)) or "none", ",".join(fixed)))
            self.assertEqual(count, len(expected))
            self.assertEqual([(r[2], r[3]) for r in self.states if r[1] == family], expected)


if __name__ == "__main__":
    unittest.main()
