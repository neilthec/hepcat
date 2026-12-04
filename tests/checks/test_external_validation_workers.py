"""Exercise failure and replay paths that well-conditioned real amplitudes rarely hit."""
import csv
from decimal import Decimal
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


DRIVER = Path(__file__).resolve().parents[2] / "csource/external_templates/validation-workers.py"


class ExternalWorkers(unittest.TestCase):
    def test_madgraph_merges_extrema_at_the_exported_precision(self):
        spec = importlib.util.spec_from_file_location("validation_workers", DRIVER)
        workers = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(workers)
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            parts = [root / "first.json", root / "second.json"]
            for index, part in enumerate(parts):
                row = dict(Kind="FixedHelicity", Helicities=[2], ExpectedExactZero=False,
                           Status="PASS", Passed=True, Mismatches=0, EvaluationErrors=0,
                           Points=10000, RequestedPoints=10000, GeneratedPoints=10000, ComparedPoints=10000,
                           FirstFailure=None, MaximumRelativeError=0, MaximumAbsoluteError=0)
                body = dict(Seed=0, Status="PASS", Passed=True, Message="OK", Rows=[row])
                part.write_text(json.dumps(body).replace('"MaximumRelativeError": 0',
                                    '"MaximumRelativeError": 1.000000000000000000' + str(index + 1) + 'e-24'))
            merged = root / "merged.json"
            workers.merge_madgraph(parts, [10000, 10000], 20000, 0, merged)
            row = json.loads(merged.read_text(), parse_float=Decimal)["Rows"][0]
            self.assertEqual(row["ComparedPoints"], 20000)
            self.assertEqual(row["MaximumRelativeError"], Decimal("1.0000000000000000002e-24"))

    def run_calchep(self, mode):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        root = Path(scratch.name)
        validator = root / "validator"
        validator.write_text(f"#!{sys.executable}\nmode = {mode!r}\n" + """
import sys
from pathlib import Path
args = dict(zip(sys.argv[1::2], sys.argv[2::2]))
count = int(args['--points'])
begin = int(args.get('--point-offset', 0))
shard = '--point-offset' in args
if mode == 'missing' and begin: sys.exit(0)
failed = begin <= 15003 < begin + count and (shard or mode != 'inconsistent')
file = Path(args['--outliers'])
file.write_text('point,hepcat,calchep,p1_0\\n' + ('15004,2,1,1\\n' if failed else ''))
print('Amplitude validation: ' + ('FAIL' if failed else 'PASS'))
print('Seed: ' + args['--seed'])
print(f'Points requested/generated/compared: {count}/{count}/{count}')
print(f'Mismatches/errors: {int(failed)}/0')
print('Maximum relative/absolute error: 0.5/1')
sys.exit(3 if failed else 0)
""")
        validator.chmod(0o755)
        output = root / "outliers.csv"
        run = subprocess.run([sys.executable, DRIVER, "calchep", "2", validator,
                              "--points", "20001", "--seed", "0", "--outliers", output],
                             capture_output=True, text=True)
        return run, root, output

    def test_precision_replay_receives_global_outlier_and_keeps_raw_reports(self):
        run, root, output = self.run_calchep("mismatch")
        self.assertEqual(run.returncode, 3, run.stderr)
        with output.open() as file:
            self.assertEqual([row["point"] for row in csv.DictReader(file)], ["15004"])
        self.assertEqual(len(list(root.glob("calchep-ranges-*/*.log"))), 2)

    def test_full_sample_replay_cannot_hide_a_failed_range(self):
        run, _, _ = self.run_calchep("inconsistent")
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("outliers differ", run.stderr)

    def test_exit_zero_without_complete_report_is_unresolved(self):
        run, _, _ = self.run_calchep("missing")
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("Incomplete CalcHEP report", run.stderr)


if __name__ == "__main__":
    unittest.main()
