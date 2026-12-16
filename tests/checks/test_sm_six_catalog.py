"""Verify coverage and signed catalog identity without expanding any shared rows."""
from pathlib import Path
import hashlib
import runpy
import unittest


ROOT = Path(__file__).resolve().parents[2]
inventory = runpy.run_path(str(ROOT / "tests/SM-6-point/inventory.py"))["inventory"]
# SHA-256 of the five parts whose signed readback is recorded in the catalog audit.
PARTS = (
    "368fd2b3126b38c48087766086970052f01a9a2cc851cb4be7abc4949077ff64",
    "6481007aa8fc83fbb77a73c0519aa45615e25fd2ada0a29861b9d96d34567dc1",
    "dcd0a3fea86cd7c0eb85468873637a108cfc8b264bd62ce09d3c0e740956cddb",
    "eae41d8e7b3c1e40fa87208a6eb722e9f99995f5eb899fb64ac490760348a9df",
    "439a535b3aaf5c9181a2de278cc8c251db70d7e1ba7572533453a42e107a9082",
)


class StandardModelSix(unittest.TestCase):
    def test_six_point_catalog(self):
        models = ROOT / "models"
        rows = list(inventory(ROOT, 6))
        families = {row[1] for row in rows}
        labels = {tuple(sorted(row[3].split(","))) for row in rows}
        self.assertEqual((len(families), len(rows), len(labels)), (2992, 6168, 5239))
        vanishing = {tuple(["G.+"] * (6 - n) + ["G.-"] * n) for n in (0, 1, 5, 6)}
        with (models / "amps2.mdl").open("rb") as primary:
            declarations = [s.split() for s in primary if s.startswith(b"AmplitudeParts ")]
        self.assertEqual(declarations, [[b"AmplitudeParts", b"6", b"5", b"5235"]])
        actual = set()
        for i, expected in enumerate(PARTS, 1):
            digest = hashlib.sha256()
            path = models / f"amps2.6.{i}.mdl"
            with path.open("rb") as part:
                header = part.readline()
                digest.update(header)
                self.assertTrue(header.startswith(b"P1 | P2 | P3 | P4 | P5 | P6 |"))
                for line in part:
                    digest.update(line)
                    if line.startswith(b"===="):
                        break
                    fields = line.split(b" | ", 7)
                    self.assertEqual(len(fields), 8)
                    key = tuple(sorted(p.decode("ascii") for p in fields[:6]))
                    self.assertNotIn(key, actual)
                    self.assertTrue(fields[7].startswith(b"Shared["), key)
                    actual.add(key)
                else:
                    self.fail(f"Missing separator in {path.name}")
                self.assertFalse(part.read(1))
            self.assertEqual(digest.hexdigest(), expected, path.name)
        self.assertEqual(actual, labels - vanishing)


if __name__ == "__main__":
    unittest.main()
