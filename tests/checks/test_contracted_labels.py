"""Leg ten must survive chain reversal, relabeling and the photon projection."""
import importlib
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks" / "publication-qed"))
poly = importlib.import_module("contracted-polynomials")
writer = importlib.import_module("write-contracted-models")


class ContractedLabels(unittest.TestCase):
    def test_brackets_and_insertion_labels(self):
        self.assertEqual(poly.deword("[31]"), ("[", 3, (), 1, "["))
        self.assertEqual(poly.deword("[{10}(2{10})1>"), ("[", 10, ((2, 10),), 1, "<"))
        mapping = list(range(11))
        mapping[3], mapping[10] = 10, 3
        self.assertEqual(poly.move_den(("t13", "s2{10}"), mapping), ("s23", "t1{10}"))
        before = {("[3(23)1>", "<2{10}>"): 1}
        canonical = poly.move_poly(before, tuple(range(11)), 1)
        self.assertEqual(poly.move_poly(poly.move_poly(before, mapping, 1), mapping, 1), canonical)
        with self.assertRaises(ValueError):
            poly.deword("[110]")

    def test_projection_to_actual_external_momentum(self):
        row = writer.row_body(["e", "E"] + ["A.+"] * 7 + ["A.-"], True, "1")
        self.assertIn("S10=10@1", row)
        self.assertIn("PropDen[Mom[Multiparticle[1,10]],Me]", row)
        row = writer.row_body(["e", "E"] + ["A.+"] * 7 + ["A.-"], False, "1")
        self.assertIn("A9=10,S10=3", row)

    def test_writer_keeps_polarization_endpoints_in_brackets(self):
        data = {"particles": ["e", "E", "A.+"], "fractions": [{
            "terms": [(1, "<31>", "[32]"), (1, "<32>", "[31]")],
            "poles": [], "divisor": 1}]}
        self.assertEqual(writer.kernel(data), "<p3,1>*[p3,2] + <p3,2>*[p3,1]")


if __name__ == "__main__":
    unittest.main()
