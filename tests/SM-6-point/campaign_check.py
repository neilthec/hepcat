"""Run with python3 tests/SM-6-point/campaign_check.py. No scheduler or reference engines required."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import runpy
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

import campaign


class CampaignTests(unittest.TestCase):
    def test_multipart_model_inputs_follow_lower_point_cuts(self):
        compare = runpy.run_path(str(Path(__file__).with_name("compare-sewing.py")))
        ordered = runpy.run_path(str(Path(__file__).parents[1]/"SM-5-point/compare-ordered.py"))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            directory = root/"models"
            directory.mkdir()
            binary = root/"runner"
            binary.write_text("runner")
            table = directory/"amps2.mdl"
            table.write_text("SM\nAmplitudeParts 5 3 3\nAmplitudeParts 6 2 2\nP1 | P2 | P3\n")
            parts = [directory/f"amps2.{n}.{i}.mdl" for n in (5, 6) for i in range(1, 4)]
            for path in parts:
                path.write_text("test")
            self.assertEqual(list(campaign.model_inputs(directory, 1)), [])
            self.assertEqual(list(campaign.model_inputs(directory, 2)), [table, *parts[:3]])
            self.assertFalse(set(parts).intersection(ordered["inputs"](binary, root)))
            signature = compare["input_signature"](root, binary)
            for path in parts[3:]:
                path.unlink()
            self.assertEqual(compare["input_signature"](root, binary), signature)
            parts[2].write_text("changed cut")
            self.assertNotEqual(compare["input_signature"](root, binary), signature)
            parts[2].unlink()
            with self.assertRaises(FileNotFoundError):
                compare["input_signature"](root, binary)

    def test_comparison_phase_timeouts_and_exit_status(self):
        comparison = runpy.run_path(str(Path(__file__).with_name("compare-sewing.py")))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            child = root/"native-test"
            child.write_text(f"#!{sys.executable}\n" + """
from pathlib import Path
import sys, time
out = Path(sys.argv[2])
out.mkdir()
mode = sys.argv[-1]
if mode == 'construction-stall':
    time.sleep(10)
(out / 'before-validation.txt').write_text('Construction seconds 0.01\\nConstruction peak RSS (bytes) 4096\\n')
time.sleep(10 if mode == 'validation-stall' else 0.7)
(out / 'status').write_text('VALIDATION_UNRESOLVED\\n')
sys.exit(7)
""")
            child.chmod(0o755)
            sig = comparison["input_signature"](root, child)
            for name, leg, budget, validation, outcome, phase in (
                    ("construction", "construction-stall", .35, 1, "TIMEOUT", "construction"),
                    ("validation", "validation-stall", 1, .15, "TIMEOUT", "validation"),
                    ("separate", "native-failure", .35, 1.5, "VALIDATION_UNRESOLVED", "validation"),
                    ("combined", "native-failure", .35, None, "TIMEOUT", "validation")):
                with self.subTest(name=name):
                    args = argparse.Namespace(root=root, binary=child, output=root/name, points=10000,
                                              seed=7, workers=1, timeout=budget, validation_timeout=validation)
                    case = {"case":"row", "sector":"pilot", "index":0, "legs":leg}
                    self.assertFalse(comparison["run_method"](args, case, "sewing", sig))
                    row = json.loads((args.output/"row"/"sewing"/"result.json").read_text())
                    self.assertEqual((row["status"], row["failed_phase"]), (outcome, phase))
                    self.assertEqual(row.get("construction_peak_bytes"), "4096" if phase == "validation" else None)
                    self.assertGreater(row["elapsed_s"], 0)
                    if outcome == "TIMEOUT":
                        self.assertLess(row["returncode"], 0)
                    else:
                        self.assertEqual(row["returncode"], 7)

    def test_import_only_complete_signed_family_and_keep_existing_passes(self):
        api = runpy.run_path(str(Path(__file__).with_name("adopt-sewing.py")))
        compare = api["comparator"]()
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)/"production"
            comparison = Path(tmp)/"comparison"
            members = {sign: ["ne", "Ne", "nm", "Nm", "Z", "A." + sign] for sign in "+-"}
            sources = {tuple(legs): comparison / ("case" + sign) / "sewing" for sign, legs in members.items()}
            def write(sign):
                legs = members[sign]
                target = sources[tuple(legs)]
                native = target/"native"
                native.mkdir(parents=True, exist_ok=True)
                (native/"inputs.txt").write_text("All-incoming legs " + " ".join(legs) + "\nSeed 17\nPoints 100000\n")
                (native/"validation.txt").write_text("Seed 17, requested points 100000\nFeynman\tPASS\t100000\t4\t0\n")
                (native/"construction.txt").write_text("Method sewing\n")
                (native/"amplitude.expr").write_text("signed expression " + sign)
                (native/"status").write_text("NATIVE_PASS\n")
                campaign.dump(target/"result.json", dict(case="case"+sign, method="sewing", final_method="sewing",
                    seed=17, points=100000, status="PASS", legs=",".join(legs), inputs_sha256="inputs",
                    native_receipt_sha256=compare.native_receipt_digest(native)))
            def adopt(signature="inputs"):
                return api["adopt"](work, "sector", "family", members, sources, signature, "binary", compare)
            dest = work/"sectors/sector/family"
            write("+")
            self.assertEqual(adopt(), "AWAITING_SIGNED_FAMILY")
            self.assertFalse(dest.exists())
            write("-")
            with self.assertRaisesRegex(ValueError, "Mismatched frozen inputs"):
                adopt("different model or binary")
            source = sources[tuple(members["-"])]/"native"
            (source/"amplitude.expr").write_text("swapped expression")
            self.assertEqual(adopt(), "INCOMPLETE_SIGNED_FAMILY")
            self.assertFalse(dest.exists())
            write("-")
            (source/"validation.txt").write_text("Seed 17, requested points 100000\nFeynman\tFAIL\t100000\t4\t1\n")
            self.assertEqual(adopt(), "INCOMPLETE_SIGNED_FAMILY")
            write("-")
            retry_root = Path(tmp) / "recoveries"
            minus = sources[tuple(members["-"])]
            retry = retry_root / minus.parent.name / minus.name
            shutil.copytree(minus, retry)
            original = campaign.read(minus / "result.json")
            replay = dict(original, inputs_sha256="revised")
            campaign.dump(retry / "result.json", replay)
            history = dict(original, retry_inputs_sha256="revised")
            campaign.dump(retry / "retry.json", dict(history, seed=18))
            campaign.dump(minus / "result.json", dict(original, status="TIMEOUT"))
            def partial():
                return api["adopt"](work, "sector", "split", members, sources, "inputs", "binary", compare,
                                    [(retry_root, "revised", "revised binary")])
            with self.assertRaisesRegex(ValueError, "Retry differs"):
                partial()
            self.assertFalse((work / "sectors/sector/split").exists())
            campaign.dump(retry / "retry.json", history)
            self.assertEqual(partial(), "ADOPTED")
            dest_split = work / "sectors/sector/split/native"
            self.assertEqual(campaign.read(dest_split / "+/constructor.json")["inputs_sha256"], "inputs")
            self.assertEqual(campaign.read(dest_split / "-/constructor.json")["binary_sha256"], "revised binary")
            write("-")
            self.assertEqual(adopt(), "ADOPTED")
            for sign, legs in members.items():
                slot = dest/"native"/sign
                self.assertTrue(campaign.native_pass(slot, legs, 100000, 17))
                self.assertEqual((slot/"amplitude.expr").read_text(), "signed expression " + sign)
                self.assertEqual(campaign.read(slot/"constructor.json")["native_receipt_sha256"],
                                 compare.native_receipt_digest(slot))
            self.assertFalse((dest/"external").exists())
            self.assertEqual(adopt(), "NATIVE_ALREADY_PRESENT")
            # An independent previously passing helicity stays in place when a
            # missing partner has to be restored.
            (dest/"native/+/amplitude.expr").write_text("existing validated result")
            (dest/"native/-/status").write_text("UNRESOLVED")
            self.assertEqual(adopt(), "ADOPTED")
            self.assertEqual((dest/"native/+/amplitude.expr").read_text(), "existing validated result")
            external = dest/"external"
            external.mkdir()
            for name in campaign.EXTERNAL_REPORTS:
                (external/name).write_text("already validated")
            (external/'engine-exits.tsv').write_text('configuration\tcalchep\tmadgraph\n0\t0\t0\n')
            (external/"status").write_text("EXTERNAL_PASS")
            campaign.seal_external(external, dest/"native", members)
            self.assertEqual(adopt(), "EXTERNAL_ALREADY_PASSED")

    def test_import_rejects_different_frozen_model(self):
        api = runpy.run_path(str(Path(__file__).with_name("adopt-sewing.py")))
        with tempfile.TemporaryDirectory() as tmp:
            w, src = Path(tmp)/"production", Path(tmp)/"comparison"
            mdl = Path("models/amps1.mdl")
            for folder, text in ((w/"checkout", "production SM"), (src, "different SM")):
                (folder/mdl).parent.mkdir(parents=True)
                (folder/mdl).write_text(text)
            (w/"manifest.tsv").write_text("frozen manifest")
            paths = ("manifest.tsv", "checkout/models/amps1.mdl")
            (w/"sha256.txt").write_text("".join(campaign.file_digest(w/p) + "  " + p + "\n" for p in paths))
            args = ["adopt-sewing.py", "--work", str(w), "--root", str(src), "--binary", "unused",
                    "--output", "unused", "--manifest", "unused"]
            with patch.object(sys, "argv", args), self.assertRaisesRegex(ValueError, "Comparison model differs"):
                api["main"]()

    def test_archived_measurement_checks_signed_receipt_before_reuse(self):
        comparison = runpy.run_path(str(Path(__file__).with_name("compare-sewing.py")))
        with tempfile.TemporaryDirectory() as tmp:
            method = Path(tmp)/"pilot02"/"sewing"
            native = method/"native"
            native.mkdir(parents=True)
            (native/"status").write_text("NATIVE_PASS\n")
            (native/"inputs.txt").write_text("All-incoming legs ne Ne nm Nm\nSeed 7\nPoints 10000\n")
            (native/"construction.txt").write_text("Method sewing\n")
            (native/"amplitude.expr").write_text("fixture\n")
            report = native/"validation.txt"
            report.write_text("Seed 7, requested points 10000\nFeynman\tPASS\t10000\t10000\t0\n")
            receipt = method/"result.json"
            receipt.write_text(json.dumps(dict(index="0", case="pilot02", sector="pilot", method="sewing",
                                               final_method="sewing", legs="ne,Ne,nm,Nm",
                                               seed=7, points=10000, status="PASS")))
            read = comparison["read_measurement"]
            self.assertEqual(read(receipt)["status"], "PASS")
            manifest = Path(tmp)/"manifest.tsv"
            manifest.write_text("index\tcase\tsector\tlegs\n0\tpilot02\tpilot\tne,Ne,nm,Nm\n"
                                "1\tpilot03\tpilot\tu,U,C,c\n")
            comparison["summarize"](argparse.Namespace(output=Path(tmp), manifest=manifest))
            with (Path(tmp)/"coverage.tsv").open() as stream:
                total = next(r for r in csv.DictReader(stream, delimiter="\t") if r["sector"] == "All sectors")
            self.assertEqual([total[k] for k in ("expected cases", "ordinary missing", "sewing pass", "sewing missing",
                                                  "both pass", "median sewing/ordinary construction time")],
                             ["2", "2", "1", "1", "0", ""])
            (native/"construction.txt").write_text("Method ordinary\n")
            self.assertEqual(read(receipt)["status"], "INVALID_RECEIPT")
            (native/"construction.txt").write_text("Method sewing\n")
            report.unlink()
            self.assertEqual(read(receipt)["status"], "INVALID_RECEIPT")

    def test_signed_benchmark_requires_exact_case_points_seed_and_checks(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            legs = ['ne', 'Ne', 'nm', 'Nm']
            (path/'status').write_text('NATIVE_PASS\n')
            (path/'amplitude.expr').write_text('fixture\n')
            (path/'inputs.txt').write_text('All-incoming legs ne Ne nm Nm\nSeed 7\nPoints 10000\n')
            header = 'Seed 7, requested points 10000\n'
            feynman = 'Feynman\tPASS\t10000\t10000\t0\n'
            report = path/'validation.txt'
            report.write_text(header + feynman)
            self.assertTrue(campaign.native_pass(path, legs, 10000, 7))
            self.assertFalse(campaign.native_pass(path, legs, 10000, 8))
            self.assertFalse(campaign.native_pass(path, list(reversed(legs)), 10000, 7))
            self.assertFalse(campaign.native_pass(path, legs, 100000, 7))
            for rows in ['', feynman + feynman, feynman.replace('10000', '9999', 1),
                         feynman.replace('PASS', 'FAIL'), feynman.rstrip()[:-1] + '1\n',
                         feynman + 'Physical\tcut\tUNRESOLVED\t0\n']:
                report.write_text(header + rows)
                self.assertFalse(campaign.native_pass(path, legs, 10000, 7), rows)

    def test_controlled_failure_cleanup_and_infrastructure_pause(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work/'sha256.txt').write_text('mock frozen inputs')
            (work/'external').write_text('mock validator')
            scratch = work/'node-scratch'
            scratch.mkdir()
            unrelated = scratch/'independent-work'
            unrelated.write_text('other job')
            cfg = dict(seed=123, cpus=1, min_free_gb=0)
            def fail(argv, log, env):
                out = Path(argv[5])
                out.mkdir()
                project = Path(env['HEPCAT_TMPDIR'])/'project'
                build = project/'build'
                build.mkdir(parents=True)
                (build/'external-configure.log').write_text('compiler diagnostics')
                configured = 0 if argv[3] in ('mismatch','replay') else 1
                (out/'engine-exits.tsv').write_text('configuration\tcalchep\tmadgraph\n%d\t1\t1\n' % configured)
                if argv[3]=='replay':
                    (build/'calchep-outliers.csv').write_text('point,value\n3,2.1\n')
                return 1
            with patch.object(campaign,'run_to_log',side_effect=fail):
                for family in ('mismatch','replay','config1','config2','config3'):
                    attempt = work/family
                    attempt.mkdir()
                    before = campaign.halt_reason(work,1)
                    self.assertFalse(before)
                    self.assertEqual(campaign.external_attempt(work,cfg,1,family,attempt,work,scratch,{}),1)
                    receipt = campaign.read(attempt/'scratch.json')
                    self.assertEqual(Path(receipt['path']).exists(), family=='replay')
                    self.assertEqual((attempt/'external/external-configure.log').read_text(),'compiler diagnostics')
                    self.assertTrue(unrelated.is_file())
            self.assertIn('external CMake configuration failed',campaign.halt_reason(work,1))
            self.assertEqual(campaign.halt_reason(work,2),'')
            faults = campaign.read(work/'faults-1.json')
            self.assertEqual(faults['protected precision replays need inspection'],['replay'])
            self.assertNotIn('mismatch',str(faults))
            campaign.dump(work/'plan-1.json',[['sector',['next']]])
            with patch.object(campaign,'submit',side_effect=AssertionError('unexpected sbatch')):
                campaign.queue(work,cfg,1,0,dict(plan=1,index=0))
            self.assertTrue(campaign.read(work/'state.json')['paused'])

    def test_slurm_waves_signed_checkpoint_and_failed_family(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            manifest = base/'cases.tsv'
            manifest.write_text('sector\tfamily\thelicity\tlegs\n'
                                'Higgs\th6\tnone\th,h,h,h,h,h\n'
                                'Vector\tz6\tnone\tZ,Z,Z,Z,Z,Z\n')
            work = base/'results'
            attempted = []
            scheduled = []
            cfg = dict(cpus=2, mem='8G', wall='02:00:00', partition=None, account=None,
                       parallel=2, wave_size=3, sectors=None, seed=861811, min_free_gb=0,
                       external=True, environment={}, python='python3')
            work.mkdir()
            (work/'sha256.txt').write_text('mock frozen inputs')
            (work/'external').write_text('mock validator')
            (work/'manifest.tsv').write_bytes(manifest.read_bytes())
            (work/'sectors').mkdir()
            inputs = 'Seed 861811\nPoints 100000\nAll-incoming legs '
            checks = 'Seed 861811, requested points 100000\nFeynman\tPASS\t100000\t10\t0\nFinalReduction\tPASS\t100000\t10\t0\n'
            def execute(argv, log, env):
                attempted.append(str(argv[0].name))
                log.write_text('mock job log')
                if argv[0].name=='native':
                    out = Path(argv[2]); out.mkdir()
                    (out/'inputs.txt').write_text(inputs + ' '.join(argv[6:]) + '\n')
                    (out/'validation.txt').write_text(checks)
                    (out/'amplitude.expr').write_text('mock expression')
                    (out/'status').write_text('NATIVE_PASS\n')
                    return 0
                out = Path(argv[5]); out.mkdir()
                if argv[3]=='z6': return 3
                (out/'status').write_text('EXTERNAL_PASS\n')
                for name in campaign.MADGRAPH_REPORTS:
                    (out/name).write_text('mock report')
                (out/'engine-exits.tsv').write_text('configuration\tcalchep\tmadgraph\n0\tSKIPPED\t0\n')
                return 0
            def scheduler(*args):
                self.assertEqual(args[0],'sbatch')
                scheduled.append(args)
                return str(len(scheduled))
            with patch.object(campaign,'capture',side_effect=scheduler), patch.object(campaign,'run_to_log',side_effect=execute):
                campaign.new_plan(work,cfg,1)
                waves=campaign.read(work/'plan-1.json')
                self.assertEqual(waves,[['Higgs',['h6']],['Vector',['z6']]])
                self.assertEqual(len(scheduled),2)
                self.assertIn('--dependency=afterany:1',scheduled[1])
                self.assertEqual(campaign.family_worker(work,cfg,'Higgs','h6'),0)
                self.assertEqual(campaign.family_worker(work,cfg,'Higgs','h6'),0)
                self.assertEqual(attempted,['native','external'])
                self.assertEqual(campaign.groups(work,cfg),[['Vector',['z6']]])
                self.assertEqual(campaign.groups(work,dict(cfg,with_calchep=True)),waves)
                hdir=work/'sectors/Higgs/h6'
                (hdir/'native/none/validation.txt').write_text(checks.split('FinalReduction')[0])
                self.assertTrue(campaign.native_pass(hdir/'native/none', ['h']*6))
                (hdir/'native/none/validation.txt').write_text(checks.replace('FinalReduction\tPASS','FinalReduction\tFAIL'))
                self.assertFalse(campaign.native_pass(hdir/'native/none', ['h']*6))
                (hdir/'native/none/validation.txt').write_text(checks)
                (hdir/'external/madgraph-comparison.json').unlink()
                self.assertEqual(campaign.groups(work,cfg),waves)
                self.assertEqual(campaign.family_worker(work,cfg,'Higgs','h6'),0)
                self.assertEqual(attempted,['native','external','external'])
                (hdir/'native/none/validation.txt').write_text(checks.replace('Feynman\tPASS','Feynman\tFAIL'))
                self.assertFalse(campaign.external_pass(hdir,{'none':['h']*6}))
                self.assertEqual(campaign.family_worker(work,cfg,'Higgs','h6'),0)
                self.assertEqual(attempted[-2:],['native','external'])
                campaign.queue(work,cfg,1,1,campaign.read(work/'state.json'))
                self.assertEqual(len(scheduled),4)
                self.assertEqual(campaign.family_worker(work,cfg,'Vector','z6'),1)
                self.assertEqual(campaign.read(work/'sectors/Vector/z6/summary.json')['status'],'EXTERNAL_INCOMPLETE')
                campaign.queue(work,cfg,1,2,campaign.read(work/'state.json'))
                self.assertTrue(campaign.read(work/'state.json')['done'])
                self.assertEqual(campaign.groups(work,dict(cfg,external=False)),[])
                self.assertEqual(campaign.groups(work,cfg),[['Vector',['z6']]])


if __name__=='__main__':
    unittest.main()
