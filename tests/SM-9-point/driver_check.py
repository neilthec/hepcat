"""Exercise the isolated SM nine-point driver without building MadGraph.

Run python3 driver_check.py /path/to/hepcat-sm-nine-point. The three
signed probes are a smoke test only. No campaign results are created.
"""
import argparse
import json
import os
from pathlib import Path
import runpy
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[2]
VERIFY = runpy.run_path(str(ROOT / "tests/SM-7-point/verify.py"))
LEGS = "ne Ne nm Nm nl Nl ne Ne h".split()
SEED = 9122601


class Driver(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.empty = self.work / "empty"
        self.empty.mkdir()
        self.seeds = self.work / "seeds"
        VERIFY["seed_catalog"]["build"](ROOT / "models", self.seeds)
        self.inputs = json.loads((self.seeds / "sewing-inputs.json").read_bytes())

    def invoke(self, name, *options, root=ROOT, error=None):
        out = self.work / name
        command = [self.binary, root, self.seeds, out, "3" if "--signed-only" in options else "100000",
                   str(SEED), "1", *LEGS, *options]
        env = dict(os.environ, HEPCAT_MG_PREPARATION_SECONDS="7200",
                   HEPCAT_SPINAS_DIR=str(self.empty), HEPCAT_MADGRAPH_DIR=str(self.empty))
        result = subprocess.run(command, cwd=self.empty, env=env, capture_output=True, text=True)
        if error is None:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr)
        return out

    def test_isolation(self):
        for mode in ("--signed-only", "--mg-only", "--export-only"):
            self.assertFalse(self.invoke("no-source", mode, error="--from-frozen").exists())
        (self.seeds / "amps2.mdl").touch()
        self.invoke("forbidden", "--freeze-only", root=self.empty, error="only the SM cubics")

    def test_frozen_family(self):
        frozen = self.invoke("frozen", "--freeze-only", root=self.empty)
        signed = self.invoke("signed", "--signed-only", "--from-frozen", frozen)
        export = self.invoke("export", "--from-frozen", frozen, "--export-only")
        family = VERIFY["members"](LEGS, leg_count=9)
        ids = {"none": 0}
        expected = VERIFY["construction"](frozen, family, ids, self.inputs, {"FROZEN"})
        self.assertEqual(set(expected), set(ids))
        for directory, status in ((signed, "SIGNED_PASS"), (export, "EXPORTED")):
            self.assertTrue((directory / "expressions").samefile(frozen / "expressions"))
            self.assertEqual(VERIFY["construction"](directory, family, ids, self.inputs, {status}), expected)
        row = VERIFY["table"](signed / "signed.tsv", ids)["none"]
        VERIFY["signed_check"](row, 3, SEED, expected["none"][1])
        self.assertGreater((export / "project/process.hcg").stat().st_size, 0)
        self.assertIn("preparation_timeout_seconds = 7200u", (export / "project/madgraph-model.inc").read_text())
        config = json.loads((export / "madevent-config.json").read_text())
        self.assertEqual(config["ParameterRules"]["lamWS"], 0)
        self.assertEqual(config["AllowedParticlePDGs"], [])

        # Preserve file size and row count, but swap one flavor in the
        # temporary archive. Reject it before starting an external build.
        graph = frozen / "expressions/0.expr"
        graph.write_bytes(graph.read_bytes().replace(b'"ne"', b'"nm"', 1))
        self.invoke("wrong-legs", "--export-only", "--from-frozen", frozen, error="wrong external legs")
        (frozen / "sewing-inputs.json").write_text("{}")
        self.invoke("wrong-inputs", "--signed-only", "--from-frozen", frozen, error="Sewing inputs differ")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    Driver.binary = parser.parse_args().binary.resolve(strict=True)
    unittest.main(argv=[str(__file__)])
