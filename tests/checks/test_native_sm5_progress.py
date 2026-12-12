"""Check that an external precision replay belongs to the original five-point run."""
import json
import runpy
import tempfile
import unittest
from unittest import mock
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

progress = runpy.run_path(str(Path(__file__).resolve().parents[1] / "SM-5-point/native-progress.py"))


class PendingSweepTest(unittest.TestCase):
    def test_additional_labeled_helicities_require_their_own_signed_checks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = root / "run-1" / "f"
            folder.mkdir(parents=True)
            (folder.parent / "results.tsv").write_text(
                "id\tfamily\tstatus\tcomplexity\tleaves\tcalchep_exit\tmadgraph_exit\n"
                "a\tweak\tNATIVE_PASS\t5\t10\t\t\n"
                "labeled-1\tweak\tLABELED_PASS\t5\t10\t\t\n"
                "f\tweak\tEXTERNAL_PASS\t\t\t0\t0\n")
            (folder / "labeled-1.particles").write_text("A.-\nA.+\nW+\nW-\nZ\n")
            families = {"weak": {"ID": "f", "CaseIDs": ["a"]}}
            with mock.patch.dict(progress["collect"].__globals__,
                                 native_pass=lambda directory, case, points: case == "a",
                                 external_status=lambda *a, **kw: "PASS"):
                self.assertEqual(progress["collect"](root, families, 100000), ({"a"}, {}))

    def test_native_sweep_checks_missing_helicities_individually(self):
        main = progress["main"]
        inventory = json.loads((Path(__file__).resolve().parents[1] / "SM-5-point/inventory.json").read_text())
        ids = [key for f in inventory["Families"] if f["Sector"] == "ElectroweakPhoton" for key in f["CaseIDs"]]
        signed = set(ids[2:])
        runner = mock.Mock(return_value=0)
        with mock.patch.dict(main.__globals__, collect=mock.Mock(side_effect=[
                (signed, {}), (signed | {ids[0]}, {}), (signed, {})]), run_family=runner), \
             mock.patch("sys.argv", ["progress", "--sector", "ElectroweakPhoton", "--native-only",
                                     "--run-pending", __file__]), redirect_stdout(StringIO()):
            self.assertEqual(main(), 0)
        runner.assert_called_once()
        self.assertEqual(runner.call_args.args[0][-3:], ["--native-only", "--case", ids[1]])

    def test_catalog_preserves_expression_and_external_checks_from_the_same_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            families = {"weak": {"ID": "f", "CaseIDs": ["a"]}}
            for i, (size, verified) in enumerate(((1, False), (5, True), (9, True))):
                run = root / f"run-{i}"
                (run / "f").mkdir(parents=True)
                text = "id\tfamily\tstatus\tcomplexity\tleaves\tcalchep_exit\tmadgraph_exit\n"
                text += f"a\tweak\tNATIVE_PASS\t{size}\t10\t\t\n"
                if verified:
                    text += "f\tweak\tEXTERNAL_PASS\t\t\t0\t0\n"
                (run / "results.tsv").write_text(text)
            sources = {}
            with mock.patch.dict(progress["collect"].__globals__, native_pass=lambda *a: True,
                                 external_status=lambda *a, **kw: "PASS"):
                progress["collect"](root, families, 100000, sources)
            self.assertEqual(sources["a"], ((False, (5, 10)), root / "run-1/f", "PASS"))

    def test_family_verified_after_initial_scan(self):
        main = progress["main"]
        results = [(set(), {}), (set(), {"hhhhh": ("PASS", None)})]
        with mock.patch.dict(main.__globals__, collect=mock.Mock(side_effect=results),
                             run_family=mock.Mock(side_effect=AssertionError("Repeated a verified family"))), \
             mock.patch("sys.argv", ["progress", "--sector", "PureHiggs", "--run-pending", __file__]), \
             redirect_stdout(StringIO()) as output:
            self.assertEqual(main(), 0)
            self.assertIn("0 families attempted", output.getvalue())


class ResumedPrecisionTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name)
        self.export = self.directory / "spinas"
        self.replay = self.export / "build/precision-replay"
        self.replay.mkdir(parents=True)
        self.summary = self.replay / "precision-summary.json"
        self.outliers = self.directory / "calchep-outliers.csv"
        for name in ("proc.cpp", "proc.hpp", "calchep-replay.json"):
            (self.export / name).write_text(name)
        self.outliers.write_text("point,hepcat,calchep\n8,1.00000000001,1.00001\n")
        (self.replay / "supplied-points.csv").write_bytes(self.outliers.read_bytes())
        for name in ("points.csv", "parameters.csv"):
            (self.replay / name).write_text(name)
        (self.directory / "calchep-comparison.log").write_text(
            "Seed: 53\nPoints requested/generated/compared: 100000/100000/100000\nMismatches/errors: 1/0\n")
        row = dict(ComparedPoints=100000, RequestedPoints=100000, Passed=True, Mismatches=0, EvaluationErrors=0)
        self.mg = dict(Passed=True, Seed=53, Rows=[
            dict(row, Kind="FixedHelicity", Helicities=[0]*5), dict(row, Kind="PolarizationSum")])
        (self.directory / "madgraph-comparison.json").write_text(json.dumps(self.mg))
        digest = progress["digest"]
        self.evidence = dict(Status="PRECISION_REPLAY_PASS", NativeControlReproducesCapture=True,
            Seed=53, Points=1, RelativeTolerance=1e-7,
            Results=dict(GCC128=dict(Status="PASS", MantissaBits=113, REALBytes=16, Errors=0, Points=1,
                                     Mismatches=0, MaximumRelativeError=2e-13),
                         Native=dict(Points=1, OriginalBitMatches=1, Errors=0)),
            ExportSourcesSHA256={p.name:digest(p) for p in self.export.iterdir() if p.is_file()},
            ManifestSHA256=digest(self.export/"calchep-replay.json"),
            PointsSHA256=digest(self.replay/"points.csv"), ParametersSHA256=digest(self.replay/"parameters.csv"))

    def verdict(self, precision_paths=None):
        self.summary.write_text(json.dumps(self.evidence))
        return progress["external_status"](self.directory, {"MasslessBosonLegs":[]}, 100000, resumed=True, precision_paths=precision_paths)

    def test_replay_matches_original_seed_outliers_and_complete_source_set(self):
        paths = {}
        self.assertEqual(self.verdict(paths), "PASS_AFTER_REPLAY")
        self.assertEqual(paths[self.directory], self.summary)
        self.evidence["Seed"] += 1
        self.assertIsNone(self.verdict())
        self.evidence["Seed"] -= 1
        self.outliers.write_text("different run")
        self.assertIsNone(self.verdict())
        self.outliers.write_bytes((self.replay/"supplied-points.csv").read_bytes())
        self.evidence["ExportSourcesSHA256"].pop("proc.hpp")
        self.assertIsNone(self.verdict())

    def test_direct_replay_requires_original_input_hash(self):
        self.evidence["SchemaVersion"] = 2
        self.assertIsNone(self.verdict())
        self.evidence["SourceOutliersSHA256"] = progress["digest"](self.outliers)
        self.assertEqual(self.verdict(), "PASS_AFTER_REPLAY")
        self.evidence["SourceOutliersSHA256"] = self.evidence["PointsSHA256"]
        self.assertIsNone(self.verdict())

    def test_common_chart_requires_both_codes_and_a_bounded_projection(self):
        self.evidence["Results"]["GCC128"].update(Status="FAIL", Mismatches=1, MaximumRelativeError=1e-5)
        self.assertIsNone(self.verdict())
        chart_file = self.replay / "calchep-chart.csv"
        chart_file.write_text("point,p1_0\n8,1\n")
        common = progress["digest"](chart_file)
        row = dict(Point=8, RawSPINAS="1.00000000001", RawCalcHEP="1.00001", UnprojectedCalcHEP="1.00001",
                   SPINAS="1", CalcHEP="0.99999999999999", RelativeError=1e-14,
                   RawToRefinedSPINASRelativeChange=9.9999999999e-12, ComponentChangeOverECM=1e-16)
        self.evidence["SameChartReplay"] = chart = dict(Status="PASS", RequestedPoints=1, ComparedPoints=1,
            SPINASMantissaBits=113, CalcHEPMantissaBits=113, Mismatches=0, Errors=0, RelativeTolerance=1e-7,
            Seed=53, Rows=[row], MaximumRelativeError=1e-14, MaximumSPINASRelativeChange=9.9999999999e-12,
            MaximumComponentChangeOverECM=1e-16,
            ComponentChangeLimitOverECM=3e-15, SourceOutliersSHA256=progress["digest"](self.outliers),
            InputSHA256=common, SPINASInputSHA256=common, CalcHEPInputSHA256=common)
        self.assertEqual(self.verdict(), "PASS_AFTER_REPLAY")
        chart.update(SharedInputMantissaBits=53, ParametersSHA256=self.evidence["ParametersSHA256"])
        self.assertEqual(self.verdict(), "PASS_AFTER_REPLAY")
        for changes in (dict(Seed=1), dict(Rows=[]), dict(ParametersSHA256="changed"),
                        dict(MaximumRelativeError=0), dict(MaximumSPINASRelativeChange=0)):
            with self.subTest(changes=changes), mock.patch.dict(chart, changes):
                self.assertIsNone(self.verdict())
        for changes in (dict(Point=7), dict(RawCalcHEP="0"), dict(SPINAS="NaN"),
                        dict(CalcHEP="0.99"), dict(RawToRefinedSPINASRelativeChange=0)):
            with self.subTest(changes=changes), mock.patch.dict(row, changes):
                self.assertIsNone(self.verdict())
        chart_file.write_text("point,p1_0\n8,2\n")
        self.assertIsNone(self.verdict())
        chart_file.write_text("point,p1_0\n8,1\n")
        chart["ComponentChangeLimitOverECM"] = 0.1
        self.assertIsNone(self.verdict())
        chart["ComponentChangeLimitOverECM"] = 3e-15
        chart["CalcHEPInputSHA256"] = "different"
        self.assertIsNone(self.verdict())


if __name__ == "__main__":
    unittest.main()
