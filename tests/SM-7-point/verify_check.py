"""Synthetic receipt tests for verify.py. These do not calculate amplitudes."""
import json
from pathlib import Path
import runpy
import tempfile
import unittest

audit = runpy.run_path(str(Path(__file__).with_name("verify.py")))


class Receipts(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        root = Path(work.name)
        self.mg = root / "mg"
        self.signed = [root / f"s{i}" for i in range(4)]
        self.legs = ["A", "A"] + 5 * ["h"]
        seeds = {"amps1.mdl": [dict(legs=["e", "E", "A.+"])] * 71,
                 "amps2.mdl": [dict(legs=list(p)) for p in audit["four_point"]]}
        header = "state\thelicity\tlegs\tbytes\n"
        construction, states = [], []
        for d in [self.mg, *self.signed]:
            (d / "expressions").mkdir(parents=True)
            (d / "status").write_text("MG_PASS" if d == self.mg else "SIGNED_PASS")
            (d / "sewing-inputs.json").write_text(json.dumps(dict(schema=2, inputs=seeds)))
        for i, h in enumerate(["++", "-+", "+-", "--"]):
            states.append([2 if v == "+" else -2 for v in h] + [0] * 5)
            legs = ["A." + sign for sign in h] + ["h"] * 5
            graph = ('HEPCAT-EXPRESSION-GRAPH 1\n7 1\n' +
                     "".join(f'"{p}" "0"\n' for p in legs) + '0 "1" 0\n')
            for d in [self.mg, self.signed[i]]:
                (d / "expressions" / f"{i}.expr").write_text(graph)
            construction.append(f"{i}\t{h}\t{','.join(legs)}\t{len(graph)}\n")
            (self.signed[i] / "construction.tsv").write_text(header + construction[-1])
            (self.signed[i] / "signed.tsv").write_text(
                "state\thelicity\tstatus\trequested\tcompared\tnonzero\tfailures\tseed\tmax_absolute\t"
                "max_relative\treplays\treplay_max_absolute\treplay_max_relative\toutlier_seed\tfailure_seed\tdetail\n"
                f"{i}\t{h}\tPASS\t3\t3\t3\t0\t12\t0\t0\t0\t0\t0\t\t\t\n")
        (self.mg / "construction.tsv").write_text(header + "".join(reversed(construction)))
        (self.mg / "engine-exits.tsv").write_text("configuration\tcalchep\tmadgraph\n0\tSKIPPED\t0\n")
        (self.mg / "madgraph-comparison.log").write_text("MadGraph helicity validation: PASS\n")
        config = dict(PhysicalPDGs=[22, 22] + 5*[25], AllowedParticlePDGs=[], Spin2=[2, 2] + 5*[0],
                      LegOrder=list(range(1, 8)), Masses=[0, 0] + 5*[125], FixedHelicitySpinSum=True,
                      MadGraphModel="tests/reference-models/madgraph/sm", ParameterRules={"lamWS": 0},
                      HelicityConfigurations=states)
        (self.mg / "madevent-config.json").write_text(json.dumps(config))
        self.reference = dict(config, Status="READY", ExternalCount=7, ExcludedParticles=[],
                              MadGraphRestriction=None, PreservedWidths=[], ZeroedWidths=[dict(Name="WZ", Value=0)])
        row = dict(Kind="FixedHelicity", ExpectedExactZero=False, Passed=True, Status="PASS",
                   FirstFailure=None, Mismatches=0, EvaluationErrors=0, Points=10000, RequestedPoints=10000,
                   GeneratedPoints=10000, ComparedPoints=10000, MaximumRelativeError=1e-12, MaximumAbsoluteError=1e-19)
        self.rows = [dict(row, Helicities=state) for state in states] + [dict(row, Kind="PolarizationSum", Helicities=[])]

    def check(self):
        report = dict(Rows=self.rows, Passed=True, Status="PASS", Seed=42, ReferenceBuildJSON=json.dumps(self.reference))
        (self.mg / "madgraph-comparison.json").write_text(json.dumps(report))
        return audit["verify"](self.signed[::-1], self.mg, self.legs, 10000, 42, signed_points=3, signed_seed=12)

    def test_sewing_inputs(self):
        manifest = json.loads((self.mg / "sewing-inputs.json").read_text())
        self.assertEqual(manifest["inputs"]["amps2.mdl"], [dict(legs=["h"] * 4)])
        manifest["inputs"]["amps2.mdl"] = [dict(legs=list(p)) for p in audit["legacy_four_point"]]
        (self.mg / "sewing-inputs.json").write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, "Invalid restricted"):
            self.check()
        manifest["schema"] = 1
        (self.mg / "sewing-inputs.json").write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, "Different sewing inputs"):
            self.check()
        for d in self.signed:
            (d / "sewing-inputs.json").write_text(json.dumps(manifest))
        self.assertEqual(self.check()["status"], "PASS")

    def test_elementary_sewing(self):
        manifest = audit["seed_catalog"]["build"](audit["ROOT"] / "models", self.mg.parent / "seeds")
        self.assertEqual(manifest["schema"], 3)
        self.assertEqual(set(manifest["inputs"]), {"amps1.mdl"})
        for d in [self.mg, *self.signed]:
            (d / "sewing-inputs.json").write_text(json.dumps(manifest))
        self.assertEqual(self.check()["status"], "PASS")
        manifest["inputs"]["amps2.mdl"] = [dict(legs=["h"] * 4)]
        (self.mg / "sewing-inputs.json").write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, "Invalid elementary"):
            self.check()

    def test_split(self):
        result = self.check()
        self.assertEqual((result["signed_comparisons"], result["madgraph_comparisons"]), (12, 50000))
        self.signed.append(self.signed[1])
        with self.assertRaisesRegex(ValueError, "duplicate signed"):
            self.check()
        self.signed = self.signed[:3]
        with self.assertRaisesRegex(ValueError, "Missing signed"):
            self.check()

    def test_graph_mismatch(self):
        graph = self.signed[1] / "expressions/1.expr"
        graph.write_text(graph.read_text().replace('"1"', '"2"'))
        with self.assertRaisesRegex(ValueError, "Different signed and MadGraph"):
            self.check()

    def test_signed_replay(self):
        path = self.signed[2] / "signed.tsv"
        receipt = path.read_text().splitlines()
        row = receipt[1].split("\t")
        row[8:10] = ["1e-8", "1e-5"]
        path.write_text(receipt[0] + "\n" + "\t".join(row) + "\n")
        with self.assertRaisesRegex(ValueError, "Invalid signed"):
            self.check()
        row[10:14] = ["1", "1e-14", "1e-11", "128"]
        path.write_text(receipt[0] + "\n" + "\t".join(row) + "\n")
        self.assertEqual(self.check()["signed_replays"], 1)

    def test_madgraph(self):
        self.reference["PreservedWidths"] = ["WZ"]
        with self.assertRaisesRegex(ValueError, "widths"):
            self.check()
        self.reference["PreservedWidths"] = []
        self.rows[1]["MaximumRelativeError"] = 1e-6
        with self.assertRaisesRegex(ValueError, "relative residual"):
            self.check()
        self.rows[1]["ComparedPoints"] -= 1
        with self.assertRaisesRegex(ValueError, "Incomplete MadGraph"):
            self.check()


if __name__ == "__main__":
    unittest.main()
