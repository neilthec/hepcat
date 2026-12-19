"""A checked zero, an absent seven-point input and an omitted test are different."""
from pathlib import Path
import runpy
import tempfile
import unittest

audit = runpy.run_path(str(Path(__file__).with_name("check_cuts.py")))


class CutAudit(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.work = Path(scratch.name)
        self.legs = "G G t T G h h h".split()
        self.parents = audit["expected_parents"](self.legs)
        self.zero = "PropDen[Mom[Multiparticle[1,2,5]],0]"
        self.missing = "PropDen[Mom[Multiparticle[1,2]],0]"
        (self.work / "audit.tsv").write_text(
            "mode\tstatus\tseed\tstate\tallowed_poles\tnonphysical\tsamples_per_cut\tchecked\tvanishing\tskipped\n"
            "residues\tAVAILABLE_PASS\t44\t0\t2\t0\t4\t0\t1\t1\n")
        (self.work / "allowed.tsv").write_text(
            f"label\tneeds_seven\n{self.zero}\t0\n{self.missing}\t1\n")
        self.lines = ["kind\tlabel\tstatus\tsamples\tdetail",
                      "Reference\tReference independence\tPASS\t0\tNo explicit Xi spinors",
                      "PoleLocations\tDenominators\tPASS\t0\tAll denominators are physical",
                      f"Spurious\t{self.zero}\tPASS\t72\tVanishing residue on an unlisted channel",
                      f"Physical\t{self.missing}\tSKIPPED\t0\tneeds {{G.+,G.-,T,h,h,h,t}}"]

    def check(self):
        (self.work / "residues.tsv").write_text("\n".join(self.lines) + "\n")
        return audit["check"](self.work, 0, 44, self.parents)

    def test_checked_zero_and_unavailable_input(self):
        self.assertEqual(self.check(), dict(four_by_six=1, five_by_five=0,
                                          skipped_three_by_seven=1, samples=72, zero_targets=1))

    def test_zero_without_an_explicit_denominator(self):
        self.lines[3] += (". Both intermediate helicities give exact zero in the matched minimal "
                          "adjoint sector. Agrees with the signed sewn product "
                          "(6 independent color projections)")
        self.assertEqual(self.check()["zero_targets"], 1)
        self.lines[3] = self.lines[3].replace("72", "60")
        with self.assertRaises(ValueError):
            self.check()

    def test_reject_incomplete_or_duplicate_results(self):
        last = self.lines[-1]
        for edit in ("", last.replace("SKIPPED", "PASS"), last.replace("T,h", "b,h"), self.lines[3]):
            self.lines[-1] = edit
            with self.assertRaises(ValueError):
                self.check()
        self.lines[-1] = last
        self.lines.pop(3)
        with self.assertRaises(ValueError):
            self.check()

    def test_reject_unsampled_and_failed_zero(self):
        self.lines[3] = self.lines[3].replace("72", "0")
        with self.assertRaises(ValueError):
            self.check()
        self.lines[3] = f"Spurious\t{self.zero}\tFAIL\t72\tMismatch"
        with self.assertRaises(ValueError):
            self.check()


if __name__ == "__main__":
    unittest.main()
