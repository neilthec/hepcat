#!/usr/bin/env python3
"""Exercise method-specific timeout recovery without running a physics calculation."""
import csv
from importlib import import_module
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

recovery = import_module("recover-timeouts")


class TimeoutRecovery(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.manifest = self.root / "inventory.tsv"
        self.case = dict(index="17", case="control", sector="test", legs="a,b,c,d")
        self.original = self.root / "original"
        self.binary = self.root / "native"
        self.binary.write_bytes(b"frozen baseline")
        models = self.root / "models"
        models.mkdir()
        (models / "amps1.mdl").write_text("model")
        self.signature = recovery.compare.input_signature(self.root, self.binary)
        with self.manifest.open("w") as f:
            writer = csv.DictWriter(f, recovery.compare.MANIFEST_FIELDS, delimiter="\t")
            writer.writeheader()
            writer.writerow(self.case)

    def original_run(self, method, status, *, boundary=False, phase=None):
        folder = self.original / "control" / method
        (folder / "native").mkdir(parents=True)
        if boundary:
            (folder / "native" / "before-validation.txt").write_text("Construction seconds 20\n")
        (folder / "run.log").write_text("    Pole projection\n")
        receipt = dict(self.case, method=method, status=status, seed=1042,
                       workers=1, points=100000, elapsed_s=55.0, inputs_sha256=self.signature)
        if phase:
            receipt["failed_phase"] = phase
        (folder / "result.json").write_text(json.dumps(receipt))

    def tickets(self, name, phase, exclude=()):
        path = self.root / name
        recovery.plan(SimpleNamespace(manifest=self.manifest, previous=self.original,
                                      tickets=path, phase=phase, exclude_plan=exclude, index=[]))
        with path.open() as f:
            return path, list(csv.DictReader(f, delimiter="\t"))

    def test_phase_and_exclusion(self):
        self.original_run("ordinary", "TIMEOUT", phase="construction")
        self.original_run("sewing", "TIMEOUT", boundary=True)
        path, late = self.tickets("late.tsv", "validation")
        self.assertEqual([(r["method"], r["stage"]) for r in late], [("sewing", "validation")])
        _, early = self.tickets("early.tsv", "construction")
        self.assertEqual([(r["method"], r["stage"]) for r in early], [("ordinary", "Pole projection")])
        self.assertEqual(self.tickets("later.tsv", "validation", [path])[1], [])

    def test_revised_binary_keeps_original_case_and_models(self):
        self.original_run("ordinary", "PASS")
        self.original_run("sewing", "TIMEOUT", phase="validation")
        path, rows = self.tickets("retry.tsv", "validation")
        self.assertEqual([r["method"] for r in rows], ["sewing"])
        new = self.root / "revision"
        new.write_bytes(b"revised algorithm")
        args = SimpleNamespace(tickets=path, ticket=0, previous=self.original, output=self.root / "retry",
                               workers=4, timeout=6600, root=self.root, binary=new, original_binary=None)
        with self.assertRaisesRegex(ValueError, "frozen inputs"):
            recovery.run(args)
        args.original_binary = self.binary

        def record(settings, case, method, signature):
            self.assertEqual(case, self.case)
            self.assertEqual(method, "sewing")
            self.assertEqual(settings.seed + int(case["index"]), 1042)
            self.assertEqual((settings.points, settings.workers, settings.timeout, settings.validation_timeout),
                             (100000, 4, 6600, None))
            self.assertEqual(signature, recovery.compare.input_signature(self.root, new))
            (settings.output / case["case"] / method).mkdir(parents=True)
            return True

        with patch.object(recovery.compare, "run_method", side_effect=record):
            self.assertEqual(recovery.run(args), 0)
        receipt = json.loads((args.output / "control" / "sewing" / "retry.json").read_text())
        self.assertEqual(receipt["inputs_sha256"], self.signature)
        self.assertEqual(receipt["retry_inputs_sha256"], recovery.compare.input_signature(self.root, new))
        (self.root / "models" / "amps1.mdl").write_text("new input")
        with self.assertRaisesRegex(ValueError, "frozen inputs"):
            recovery.run(args)


if __name__ == "__main__":
    unittest.main()
