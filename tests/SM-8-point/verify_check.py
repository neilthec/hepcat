"""Synthetic receipt checks. These tests do not calculate amplitudes."""
import hashlib
import json
from pathlib import Path
import runpy
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
audit = runpy.run_path(str(HERE / "verify.py"))
seeds = runpy.run_path(str(HERE.parent / "SM-6-point/sewing_seeds.py"))


class Receipts(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        root = Path(scratch.name)
        self.mg = root / "mg"
        self.signed = [root / "s0", root / "s1"]
        self.legs = "e E A ne Ne h h A".split()
        inputs = seeds["build"](HERE.parents[1] / "models", root / "seeds")
        for d in [self.mg, *self.signed]:
            (d / "expressions").mkdir(parents=True)
            (d / "status").write_text("MG_PASS" if d == self.mg else "SIGNED_PASS")
            (d / "sewing-inputs.json").write_text(json.dumps(inputs))
            (d / "construction.tsv").write_text("state\thelicity\tlegs\tbytes\n")
        for d in self.signed:
            (d / "signed.tsv").write_text(
                "state\thelicity\tstatus\trequested\tcompared\tnonzero\tfailures\tseed\tmax_absolute\t"
                "max_relative\treplays\treplay_max_absolute\treplay_max_relative\toutlier_seed\tfailure_seed\tdetail\n")
        helicities = []
        for i, h in enumerate(["++", "-+", "+-", "--"]):
            # The first photon occupies bit zero. Both neutrinos are crossed.
            helicities.append([0, 0, 2 if h[0] == "+" else -2, 1, -1, 0, 0, 2 if h[1] == "+" else -2])
            names = ["e", "E", "A." + h[0], "ne", "Ne", "h", "h", "A." + h[1]]
            graph = ("HEPCAT-EXPRESSION-GRAPH 1\n8 1\n" +
                     "".join(f'"{p}" "0"\n' for p in names) + f'0 "{int(i != 1)}" 0\n')
            signed = self.signed[i % 2]
            for d in [self.mg, signed]:
                (d / f"expressions/{i}.expr").write_text(graph)
                with (d / "construction.tsv").open("a") as table:
                    table.write(f"{i}\t{h}\t{','.join(names)}\t{len(graph)}\n")
            with (signed / "signed.tsv").open("a") as table:
                table.write(f"{i}\t{h}\tPASS\t100000\t100000\t100000\t0\t42\t0\t0\t0\t0\t0\t\t\t\n")
        (self.mg / "engine-exits.tsv").write_text("configuration\tcalchep\tmadgraph\n0\tSKIPPED\t0\n")
        (self.mg / "madgraph-comparison.log").write_text("MadGraph helicity validation: PASS\n")
        config = dict(PhysicalPDGs=[11, -11, 22, -12, 12, 25, 25, 22], AllowedParticlePDGs=[],
                      Spin2=[1, 1, 2, 1, 1, 0, 0, 2], LegOrder=list(range(1, 9)),
                      Masses=[.000511, .000511, 0, 0, 0, 125, 125, 0], FixedHelicitySpinSum=True,
                      MadGraphModel="tests/reference-models/madgraph/sm", ParameterRules={"lamWS": 0},
                      HelicityConfigurations=helicities)
        (self.mg / "madevent-config.json").write_text(json.dumps(config))
        self.reference = dict(config, Status="READY", ExternalCount=8, ExcludedParticles=[],
                              MadGraphRestriction=None, PreservedWidths=[], ZeroedWidths=[dict(Name="WZ", Value=0)])
        row = dict(Kind="FixedHelicity", ExpectedExactZero=False, Passed=True, Status="PASS",
                   FirstFailure=None, Mismatches=0, EvaluationErrors=0, Points=100000, RequestedPoints=100000,
                   GeneratedPoints=100000, ComparedPoints=100000, MaximumRelativeError=1e-12, MaximumAbsoluteError=1e-19)
        self.rows = [dict(row, Helicities=h) for h in helicities] + [dict(row, Kind="PolarizationSum", Helicities=[])]
        self.rows[1].update(ExpectedExactZero=True, ZeroAbsoluteTolerance=1e-22,
                            MaximumRelativeError=1., MaximumAbsoluteError=1e-25)

    def check(self):
        report = dict(Rows=self.rows, Passed=True, Status="PASS", Seed=42, ReferenceBuildJSON=json.dumps(self.reference))
        (self.mg / "madgraph-comparison.json").write_text(json.dumps(report))
        return audit["verify"](self.signed[::-1], self.mg, self.legs, 100000, 42)

    def test_complete_and_split(self):
        result = self.check()
        self.assertEqual((result["signed_comparisons"], result["madgraph_comparisons"]), (400000, 500000))
        self.assertEqual(len(audit["members"](["G"] * 8)), 256)
        with self.assertRaises(ValueError):
            audit["members"](self.legs[:-1])
        self.signed.pop()
        with self.assertRaisesRegex(ValueError, "Missing signed"):
            self.check()

    def test_nonzero_graph_requires_a_nonzero_probe(self):
        path = self.signed[0] / "signed.tsv"
        data = path.read_text().splitlines()
        row = data[1].split("\t")
        row[5] = "0"
        data[1] = "\t".join(row)
        path.write_text("\n".join(data) + "\n")
        with self.assertRaisesRegex(ValueError, "Invalid signed comparison"):
            self.check()

    def test_disjoint_madgraph_runs(self):
        self.check()
        report = self.mg / "madgraph-comparison.json"
        data = json.loads(report.read_bytes())
        report.unlink()
        for row in data["Rows"]:
            for key in ("Points", "RequestedPoints", "GeneratedPoints", "ComparedPoints"):
                row[key] = 50000
        for offset in (50000, 0):
            d = self.mg / "ranges" / str(offset)
            d.mkdir(parents=True)
            for name in ("madevent-config.json", "madgraph-comparison.log"):
                (d / name).write_bytes((self.mg / name).read_bytes())
            (d / "madgraph-comparison.json").write_text(json.dumps(data))
            (d / "range.tsv").write_text(f"offset\tpoints\tseed\tsource\n{offset}\t50000\t42\t1\n")
            (d / "command").write_text(f"validator --points 50000 --point-offset {offset} --seed 42 "
                                       "--workers 2 --report madgraph-comparison.json")
            (d / "drivers.sha").write_text("a" * 64 + "  validator\n")
            (d / "graphs.sha256").write_text("".join(
                hashlib.sha256(g.read_bytes()).hexdigest() + "  expressions/" + g.name + "\n"
                for g in (self.mg / "expressions").glob("*.expr")))
            (d / "run-exit.tsv").write_text("madgraph\n0\n")
        def verify():
            return audit["verify"](self.signed, self.mg, self.legs, 100000, 42)
        result = verify()
        self.assertEqual((result["ranges"], result["madgraph_comparisons"]), (2, 500000))
        (d / "range.tsv").write_text("offset\tpoints\tseed\tsource\n1\t50000\t42\t1\n")
        with self.assertRaisesRegex(ValueError, "command"):
            verify()
        command = d / "command"
        command.write_text(command.read_text().replace("offset 0", "offset 1"))
        with self.assertRaisesRegex(ValueError, "Missing or overlapping"):
            verify()

    def test_eighth_leg(self):
        path = self.signed[0] / "expressions/0.expr"
        lines = path.read_text().splitlines(keepends=True)
        lines[9] = lines[9].replace("A.+", "A.-")
        path.write_text("".join(lines))
        with self.assertRaisesRegex(ValueError, "external particles"):
            self.check()

    def test_zero_only_on_corresponding_graph(self):
        a, b = self.rows[1], self.rows[2]
        a["Helicities"], b["Helicities"] = b["Helicities"], a["Helicities"]
        with self.assertRaisesRegex(ValueError, "zero frozen graph"):
            self.check()

    def test_sum_needs_all_graphs_zero(self):
        self.rows[-1].update(ExpectedExactZero=True, ZeroAbsoluteTolerance=1e-22, MaximumAbsoluteError=0.)
        with self.assertRaisesRegex(ValueError, "zero frozen graph"):
            self.check()

    def test_sum_and_point_count(self):
        self.rows[-1]["ComparedPoints"] -= 1
        with self.assertRaisesRegex(ValueError, "Incomplete MadGraph"):
            self.check()
        self.rows.pop()
        with self.assertRaisesRegex(ValueError, "helicity rows"):
            self.check()

    def test_crossing(self):
        self.reference["PhysicalPDGs"][3] *= -1
        with self.assertRaisesRegex(ValueError, "crossing"):
            self.check()


if __name__ == "__main__":
    unittest.main()
