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
from channels import FIVE, SIX, SEVEN, code, kinematics


def canonical(legs):
    def ordered(p):
        return sorted(p[:2]) + sorted(p[2:])
    return tuple(min(ordered(legs), ordered(legs.translate(str.maketrans("eE","Ee")))))


class TestInclusiveRates(unittest.TestCase):
    def test_retained_survey(self):
        import sys
        host = folder.parents[1]/'csource/qed_nlo/madevent'
        sys.path.insert(0, str(host))
        try:
            fixed = runpy.run_path(str(host/'run.py'))['fixed_grid']
        finally:
            sys.path.pop(0)
        raw = '1 2 3 4 5 5\n3 0 1 0 0 -1\n4 0 1 0 0 0\n5 0 1 0 0 2\n<lo_statistics>'
        x, e = fixed(raw)
        self.assertEqual(x, 1.)
        self.assertAlmostEqual(e, 21**.5 / 7)
        with self.assertRaises(ValueError):
            fixed(raw.replace('4 0 1', '3 0 1'))

    def test_three_integrations(self):
        compare = runpy.run_path(str(folder/'qed-nlo-crosscheck.py'))
        options = SimpleNamespace(calchep=Path("ch"), madgraph=Path("mg"),
                                  output=Path("out"), library=Path("lib"),
                                  collier=Path("tensor"), ninja=Path("ninja"),
                                  sample=None, seed=7512)
        for options.process in SEVEN:
            ch, me, mg = list(compare['commands'](options))
            for cmd in (ch, me):
                i = cmd.index('--terms')
                self.assertEqual(cmd[i+1:i+4], ['4','5','2'])
                self.assertNotIn('--matrix-library', cmd)
                self.assertEqual(cmd[cmd.index('--process')+1], options.process)
            self.assertEqual('--massless-phase-space' in me, options.process == 'eEaaaaa')
            self.assertNotIn('--library', mg)
            self.assertEqual(mg.count('--sample'), 4)
            self.assertEqual(mg[mg.index('--channels')+1], options.process)
            self.assertIn('--strict-poles', mg)

    def test_all_crossings(self):
        def charge(s):
            return s.count("E")-s.count("e")
        for n, labels in [(5, FIVE), (6, SIX), (7, SEVEN)]:
            expected = {canonical(s) for p in itertools.product("eEa",repeat=n)
                        for s in ["".join(p)] if charge(s[:2]) == charge(s[2:])}
            if n % 2:
                expected.remove(canonical("a"*n))
            self.assertEqual(expected, set(map(canonical,labels)))
            self.assertEqual(len(expected), len(labels))
            self.assertEqual(len(labels), len({code(l).lower() for l in labels}))

    def test_thresholds(self):
        for label in FIVE+SIX+SEVEN:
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

    def test_seven_point_grid_spread(self):
        a = dict(process="eEaaaaa", seed=11, unrescued=0,rate_pb=1.,error_pb=.01,cpu_s=12)
        b = dict(a,seed=12,rate_pb=3.,error_pb=.1)
        self.assertEqual(rates.native([a,b],"eEaaaaa"),(2.,1.,24.))
        x,e,t = rates.native([a,dict(b,rate_pb=1.)],"eEaaaaa")
        self.assertEqual((x,t),(1.,24.))
        self.assertAlmostEqual(e,(.01**2+.1**2)**.5/2)

    def test_native_stability(self):
        r = dict(process="eEaaa", seed=32, unrescued=0,rate_pb=1,error_pb=.02,cpu_s=12)
        self.assertEqual(rates.native([r],"eEaaa"), (1,.02,12))
        for bad in ([],[r,r],[dict(r,unrescued=1)],[dict(r,error_pb=float("nan"))]):
            with self.assertRaises(ValueError):
                rates.native(bad,"eEaaa")


if __name__ == "__main__":
    unittest.main()
