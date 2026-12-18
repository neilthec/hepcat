"""Verify coverage and signed catalog identity without expanding any shared rows."""
from pathlib import Path
import hashlib
import runpy
import unittest


ROOT = Path(__file__).resolve().parents[2]
inventory = runpy.run_path(str(ROOT / "tests/SM-6-point/inventory.py"))["inventory"]
# SHA-256 of the parts whose signed readback is recorded in the catalog audit.
PARTS = (
    "7987c579019a1b6d2c67123c7db3e70ca50a9f3c81b94bc1db416d3d51d296d7",
    "9d64583e1f7f0354d58030f32fe762c2862e2e07c937e9ae136938c341abc81f",
    "254e594d77a9815e13c5e0a67d31c3efed2a0b939afd9f3ae6a738520d035ec9",
    "e415be266a5b652a762c7acab46aa8d6f11c2a3dcb6d9cf3e400ee5f65941397",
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
        self.assertEqual(declarations, [[b"AmplitudeParts", b"6", str(len(PARTS)).encode("ascii"), b"5235"]])
        self.assertEqual(
            set(models.glob("amps2.6.*.mdl")),
            {models / f"amps2.6.{i}.mdl" for i in range(1, len(PARTS) + 1)},
        )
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
