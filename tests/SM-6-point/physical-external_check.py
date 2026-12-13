"""Synthetic receipt controls for the fresh five- and six-point SM runs."""
import itertools
import json
from pathlib import Path
import runpy
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
driver = runpy.run_path(str(Path(__file__).with_name("physical-external.py")))


class PhysicalExport(unittest.TestCase):
    def test_crossing(self):
        members = {"none": ["ne", "Ne", "nm", "Nm", "Z"]}
        pdgs, _, _, states = driver["external_states"](ROOT / "models/prtcls1.mdl", members, 5)
        self.assertEqual(pdgs, [12, -12, -14, 14, 23])
        self.assertEqual(states, {(-1, 1, 1, -1, 0)})
        members = {"".join(x): ["G." + h for h in x] for x in itertools.product("+-", repeat=6)}
        pdgs, _, _, states = driver["external_states"](ROOT / "models/prtcls1.mdl", members, 6)
        self.assertEqual(pdgs, [21] * 6)
        self.assertEqual(len(states), 64)
        del members["-+-+-+"]
        with self.assertRaisesRegex(ValueError, "Incomplete helicity"):
            driver["external_states"](ROOT / "models/prtcls1.mdl", members, 6)

    def test_engine_and_pole_evidence(self):
        for legs in (5, 6):
            with self.subTest(leg_count=legs), tempfile.TemporaryDirectory() as temp:
                self.check_receipts(Path(temp), legs)

    def check_receipts(self, path, count):
        # Only receipt structure is tested here. Use one signed input and
        # separate fixed and summed rows even when no external spin is free.
        native = path / "none"
        native.mkdir()
        members = {"none": ["h"] * count}
        (native / "amplitude.expr").write_text("sample")
        (native / "status").write_text("NATIVE_PASS\n")
        (native / "inputs.txt").write_text("All-incoming legs" + " h"*count + "\nPoints 100000\nSeed 12\n")
        (native / "validation.txt").write_text(
            "Seed 12, requested points 100000\nFeynman\tPASS\t100000\t100000\t0\n" +
            "".join(k + "\tlabel\tPASS\n" for k in ("Physical", "Spurious", "HighEnergy", "Reference")))
        poles = native / "physical-poles.txt"
        poles.write_text(f"Nonphysical denominators 0\nLower multiplicity through {count - 1}\n")
        (path / "status").write_text("EXTERNAL_PASS\n")
        (path / "madgraph-comparison.log").write_text("MadGraph helicity validation: PASS\n")
        ch = "0" if count == 5 else "SKIPPED"
        (path / "engine-exits.tsv").write_text(f"configuration\tcalchep\tmadgraph\n0\t{ch}\t0\n")
        config = dict(PhysicalPDGs=[25] * count, AllowedParticlePDGs=[], Spin2=[0] * count,
                      LegOrder=list(range(1, count+1)), Masses=[125] * count, FixedHelicitySpinSum=False,
                      MadGraphModel="tests/reference-models/madgraph/sm", ParameterRules={"lamWS": 0},
                      HelicityConfigurations=[[0] * count])
        (path / "madevent-config.json").write_text(json.dumps(config))
        if count == 5:
            (path / "calchep-comparison.log").write_text(
                "Amplitude validation: PASS\nSeed: 42\nPoints requested/generated/compared: 100000/100000/100000\n"
                "Mismatches/errors: 0/0\nMaximum relative/absolute error: 0/0\n")
            calc = dict(config, Status="AVAILABLE", Supported=True, ModelNumber=1,
                        ModelDirectory="tests/reference-models/calchep")
            (path / "calchep-replay.json").write_text(json.dumps(dict(CalcHEPValidation=calc)))
        reference = dict(config, Status="READY", ExternalCount=count, ExcludedParticles=[],
                         MadGraphRestriction=None, PreservedWidths=[], ZeroedWidths=[{"Name": "WZ", "Value": 0}])
        row = dict(Kind="FixedHelicity", Helicities=[0] * count, ExpectedExactZero=False, Passed=True,
                   Status="PASS", FirstFailure=None, Mismatches=0, EvaluationErrors=0, Points=100000,
                   RequestedPoints=100000, GeneratedPoints=100000, ComparedPoints=100000,
                   MaximumRelativeError=1e-13, MaximumAbsoluteError=1e-24)
        rows = [row, dict(row, Kind="PolarizationSum", Helicities=[])]

        def check():
            data = dict(Rows=rows, Passed=True, Status="PASS", Seed=42, ReferenceBuildJSON=json.dumps(reference))
            (path / "madgraph-comparison.json").write_text(json.dumps(data))
            return driver["audit"](ROOT, "sample", members, path, path, 42, count)

        self.assertEqual(check()["calchep"], "PASS" if count == 5 else "SKIPPED")
        row["MaximumRelativeError"] = 1
        with self.assertRaisesRegex(ValueError, "relative residual"):
            check()
        for r in rows:
            r.update(ExpectedExactZero=True, ZeroAbsoluteTolerance=1e-22)
        self.assertEqual(check()["max_zero_absolute"], 1e-24)
        row["MaximumAbsoluteError"] = 1e-21
        with self.assertRaisesRegex(ValueError, "Exact-zero"):
            check()
        row["MaximumAbsoluteError"] = 1e-24
        reference["PreservedWidths"] = ["WZ"]
        with self.assertRaisesRegex(ValueError, "widths"):
            check()
        reference["PreservedWidths"] = []
        poles.write_text("Nonphysical denominators 1\n")
        with self.assertRaisesRegex(ValueError, "physical-only"):
            check()


if __name__ == "__main__":
    unittest.main()
