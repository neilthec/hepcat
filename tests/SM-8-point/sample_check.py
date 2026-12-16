"""Check the selection in the opposite direction, by adding a leg to seven."""
from collections import Counter
from pathlib import Path
import runpy
import unittest

sample = runpy.run_path(str(Path(__file__).with_name("sample.py")))
sm = sample["sm"]
key = sample["species_key"]


class Selection(unittest.TestCase):
    def test_no_cubic_extension_of_the_previous_sample(self):
        root = sample["ROOT"]
        raw, _, _ = sm.read_particles(root / "models/prtcls1.mdl")
        anti = {sm.species(p): sm.species(q) for p, q in raw.items()}
        vertices = sm.read_vertices(root / "models/amps1.mdl", raw)
        known = sample["known_parents"](anti)
        self.assertEqual(len(known), 637)
        self.assertIn(key("W+ W- h h h h h".split()), known)
        self.assertIn(key("l L l L l L A".split()), known)
        self.assertIn(key("G G G G G G G".split()), known)
        # This direction starts with each saved family. Open any one leg
        # using a cubic with the opposite charge on that leg.
        expansions = {p: set() for p in anti}
        for vertex in vertices:
            if len(vertex) == 3:
                for i, incoming in enumerate(vertex):
                    expansions[sm.species(raw[incoming])].add(key(vertex[:i] + vertex[i+1:]))
        excluded = {key(parent[:i] + parent[i+1:] + pair)
                    for parent in known for i, p in enumerate(parent) for pair in expansions[p]}
        self.assertEqual(len(excluded), 10319)
        self.assertIn(("G",) * 8, excluded)
        self.assertIn(("h",) * 8, excluded)
        rows, states, cuts = sample["select"](root)
        picked = {key(text.split()) for _, _, _, text, _ in rows}
        self.assertFalse(picked & excluded)
        self.assertEqual(len(picked), 100)
        self.assertEqual(len({r[1] for r in rows}), 18)
        self.assertEqual(len({p for item in picked for p in item}), 30)
        self.assertEqual(len(states), 242)
        self.assertEqual(sum(r[-1] for r in rows), len(states))
        needed = Counter(i for i, _, _, _, _, connected in cuts if connected)
        self.assertEqual(len(needed), len(rows))
        self.assertEqual(sum(needed.values()), 1418)


if __name__ == "__main__":
    unittest.main()
