"""Check QED reaction coverage and the higher-point comparison contract."""
import importlib.util
import itertools
from pathlib import Path
from types import SimpleNamespace
import unittest
import runpy

folder = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("nlo_rates", folder/"qed-nlo-higher.py")
rates = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rates)
from channels import FIVE, SIX, code, kinematics


def canonical(legs):
    def ordered(p):
        return sorted(p[:2]) + sorted(p[2:])
    return tuple(min(ordered(legs), ordered(legs.translate(str.maketrans("eE","Ee")))))


class TestInclusiveRates(unittest.TestCase):
    def test_all_crossings(self):
        def charge(s):
            return s.count("E")-s.count("e")
        for n, labels in [(5, FIVE), (6, SIX)]:
            expected = {canonical(s) for p in itertools.product("eEa",repeat=n)
                        for s in ["".join(p)] if charge(s[:2]) == charge(s[2:])}
            if n == 5:
                expected.remove(canonical("aaaaa"))
            self.assertEqual(expected, set(map(canonical,labels)))
            self.assertEqual(len(expected), len(labels))
            self.assertEqual(len(labels), len({code(l).lower() for l in labels}))

    def test_thresholds(self):
        for label in FIVE+SIX:
            energy, cut = kinematics(SimpleNamespace(mass=1.,roots=None),label)
            self.assertGreater(energy, max(sum(c != "a" for c in s)
                                           for s in (label[:2],label[2:])))
            self.assertEqual(cut, 0.8 if len(label.replace("a","")) >= 4 else 1.)

    def test_signed_weights(self):
        rows = [dict(process="eEaaa", term=t, mass=1, roots=2.5, angle_cut=1,
                     inverse_alpha=137.035999084, profile=.5, rate_pb=x,
                     error_pb=e, cpu_s=1, evaluations=100)
                for t,x,e in [("2",-1,2),("4",8,3),("5",3,6)]]
        self.assertEqual(rates.hepcat(rows,"eEaaa"),(10,7,3))
        for bad in (rows[:2],rows+[rows[0]],rows[:2]+[dict(rows[2],profile=.1)]):
            with self.assertRaises(ValueError):
                rates.hepcat(bad,"eEaaa")

    def test_budget(self):
        schedule = runpy.run_path(str(folder / "qed-nlo-schedule.py"))["schedule"]
        common = dict(process="eEaaa",mass=1,roots=2.5,angle_cut=1,
                      inverse_alpha=137.035999084,profile=.5,rate_pb=1,
                      evaluations=100000,error_pb=.01)
        rows = [dict(common,term=i,cpu_s=16 if i==5 else 1) for i in (2,4,5)]
        allocation = list(schedule(rows,1.))
        self.assertEqual([m for m,_,_ in allocation],[2,4,5])
        self.assertLess(allocation[2][1], allocation[1][1])
        with self.assertRaises(ValueError):
            list(schedule(rows[1:],1.))
        with self.assertRaises(ValueError):
            list(schedule(rows + [rows[1]],1.))
        with self.assertRaises(ValueError):
            list(schedule(rows[:2]+[dict(rows[2],cpu_s=0)],1.))

    def test_native_stability(self):
        r = dict(process="eEaaa", seed=32, unrescued=0,rate_pb=1,error_pb=.02,cpu_s=12)
        self.assertEqual(rates.native([r],"eEaaa"), (1,.02,12))
        for bad in ([],[r,r],[dict(r,unrescued=1)],[dict(r,error_pb=float("nan"))]):
            with self.assertRaises(ValueError):
                rates.native(bad,"eEaaa")


if __name__ == "__main__":
    unittest.main()
