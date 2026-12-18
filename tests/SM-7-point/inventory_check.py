#!/usr/bin/env python3
"""Audit the complete seven-point inventory and the original sample."""
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

sample = runpy.run_path(str(Path(__file__).with_name("sample.py")))
sm = sample["sm"]
root = sample["ROOT"]


class Inventory(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows, cls.states = sample["select"](root, all_families=True)

    def test_sample_preserved(self):
        rows, states = sample["select"](root)
        self.assertEqual((len(rows), len(states)), (100, 370))
        self.assertEqual(self.rows[:100], rows)
        # The legacy sample lists helicities lexicographically. The full
        # inventory uses C++ state order for direct indexing with --state.
        self.assertCountEqual(self.states[:370], states)
        self.assertEqual([s[2] for s in states if s[1] == rows[7][2]],
                         ["++", "+-", "-+", "--"])

    def test_all_species(self):
        # Independent connectivity check only. Neither the selection nor
        # the construction reads the validation model.
        with patch.dict(sys.modules, inventory=sm):
            audit = runpy.run_path(str(root / "tests/SM-6-point/inventory_check.py"))
        expected = audit["feynman_families"](root, 7)
        signatures = {tuple(sorted(row[3].split())) for row in self.rows}
        self.assertEqual(len(self.rows), 8848)
        self.assertEqual(len(signatures), len(self.rows))
        self.assertEqual(signatures, expected)
        self.assertEqual({row[1] for row in self.rows}, set(sm.SECTORS))
        self.assertEqual(len({row[2] for row in self.rows}), len(self.rows))
        self.assertEqual([sample["SEED_BASE"] + row[0] for row in self.rows],
                         list(range(7121501, 7130349)))

    def test_labeled_states(self):
        self.assertEqual(len(self.states), 21705)
        offset = 0
        for _, sector, family, text, count in self.rows:
            legs = text.split()
            vectors = [i for i, p in enumerate(legs) if p in ("A", "G")]
            self.assertEqual(count, 1 << len(vectors))
            for state in range(count):
                fixed = legs.copy()
                signs = ""
                for bit, i in enumerate(vectors):
                    sign = "-" if state & (1 << bit) else "+"
                    signs += sign
                    fixed[i] += "." + sign
                # Only the two all-alike seven-gluon states lack a tree.
                # Other amplitudes can still vanish after summing trees.
                supported = int(fixed != ["G.+"] * 7 and fixed != ["G.-"] * 7)
                self.assertEqual(self.states[offset + state],
                                 (sector, family, signs or "none", ",".join(fixed), supported))
            offset += count
        self.assertEqual(offset, len(self.states))


if __name__ == "__main__":
    unittest.main()
