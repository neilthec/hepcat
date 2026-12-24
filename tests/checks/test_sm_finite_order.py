"""Physical order, multiplicities and error paths of finite 2-to-2 host exports."""
from copy import deepcopy
from importlib.util import module_from_spec, spec_from_file_location
from itertools import permutations
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest

path = Path(__file__).resolve().parents[2]/"csource/sm_loop_hosts/finite_order.py"
spec = spec_from_file_location("sm_finite_order", path)
order = module_from_spec(spec)
spec.loader.exec_module(order)


def manifest(provider, names, masses):
    return dict(status="available", incoming_count=2, weight="loop squared",
                provider=provider, legs=names.split(), masses=masses)


class FiniteOrder(unittest.TestCase):
    def test_gluon_inverse(self):
        original = manifest("gluon_lepton", "G G e E", [0., 0., .0005, .0005])
        data = deepcopy(original)
        # The daughter factorial changes too. At fixed energy and corresponding
        # angles the ratio of event weights before phase space is 256 / 4 / 2.
        inverse = order.reorder(data, "e E G G".split())
        self.assertEqual(inverse["masses"], [.0005, .0005, 0., 0.])
        self.assertEqual(inverse["finite_order"], dict(
            source=data["legs"], method="CPT", cosine_sign=-1,
            source_states=256, beam_states=4))
        self.assertEqual(data, original)
        self.assertEqual(order.reorder(data, data["legs"]), original)
        with self.assertRaises(ValueError):
            order.reorder(inverse, original["legs"])

    def test_orientation_and_single_helicity(self):
        data = manifest("neutrino_boson", "A Z ne Ne", [0., 91., 0., 0.])
        for reverse in (False, True):
            for swap1, swap2 in ((False, False), (True, False), (False, True), (True, True)):
                first, last = ("Ne ne", "A Z") if reverse else ("A Z", "ne Ne")
                target = first.split()[::-1 if swap1 else 1]+last.split()[::-1 if swap2 else 1]
                out = order.reorder(data, target)
                self.assertEqual(out["legs"], target)
                self.assertEqual(out["masses"], [91. if x=="Z" else 0. for x in target])
                if out==data:
                    continue
                projection = out["finite_order"]
                self.assertEqual(projection["cosine_sign"], -1 if swap1 != swap2 else 1)
                self.assertEqual(projection["beam_states"], 1 if reverse else 6)
                self.assertEqual(projection["source_states"], 6)

    def test_neutral_mixed_beams(self):
        data = manifest("neutral_boson", "A A Z h", [0., 0., 91., 125.])
        for target in set(permutations(data["legs"])):
            out = order.reorder(data, target)
            self.assertEqual(out["legs"], list(target))
            self.assertEqual(out["masses"], [dict(A=0., Z=91., h=125.)[x] for x in target])
            if target[:2].count("A")==1:
                self.assertEqual(out["channel"], "".join(target))
                self.assertEqual(out["finite_order"]["method"], "reconstruct")
                self.assertNotIn("cosine_sign", out["finite_order"])

    def test_massive_elastic_region(self):
        data = manifest("neutral_elastic", "Z Z h h", [91.,91.,125.,125.])
        data.update(weight="Born + 2 Re(Born* virtual)", channel="ZZhh")
        for first in ("Zh","hZ"):
            for second in ("Zh","hZ"):
                key=first+second
                out=order.reorder(data, list(key))
                self.assertEqual(out["masses"], [91. if i=="Z" else 125. for i in key])
                self.assertEqual(out["weight"], data["weight"])
                self.assertEqual(out["channel"], key)
                self.assertEqual(out["finite_order"]["method"], "reconstruct")
        self.assertEqual(data["channel"], "ZZhh")

    def test_cli_rejects_radiation_map_and_wrong_native_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            data = manifest("neutral_elastic", "Z Z h h", [91.,91.,125.,125.])
            data.update(weight="Born + 2 Re(Born* virtual)",energy_GeV=500.,abs_cos_max=.8)
            (folder/"integration.json").write_text(json.dumps(data))
            command = [sys.executable, "-B", "-c",
                       "import sys; from pathlib import Path; "
                       f"sys.path.insert(0,{str(path.parent)!r}); "
                       "import integrate; integrate.main(Path.cwd())",
                       "--build", ".", "--physical-order", "h", "h", "Z", "Z"]
            for options,reason in ((["--map-cut"], "unrecognized arguments: --map-cut"),
                                   (["--native-ufo", "."], "No automatic native MG comparison")):
                test = subprocess.run(command+options,cwd=folder,text=True,capture_output=True)
                self.assertEqual(test.returncode,2,test.stderr)
                self.assertIn(reason,test.stderr)
                self.assertFalse((folder/"integration").exists())

    def test_precision_requires_native_reference(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            data = manifest("gluon_lepton","G G e E",[0.,0.,.0005,.0005])
            data.update(energy_GeV=500.,abs_cos_max=.8)
            (folder/"integration.json").write_text(json.dumps(data))
            command = [sys.executable, "-B", "-c",
                       "import sys; from pathlib import Path; "
                       f"sys.path.insert(0,{str(path.parent)!r}); "
                       "import integrate; integrate.main(Path.cwd())",
                       "--build",".","--physical-order","G","e","G","e",
                       "--precision","quadruple"]
            test = subprocess.run(command,cwd=folder,text=True,capture_output=True)
            self.assertEqual(test.returncode,2,test.stderr)
            self.assertIn("--precision requires a native comparison",test.stderr)
            self.assertFalse((folder/"integration").exists())

    def test_neutrino_elastic(self):
        for b in ("ne","nm"):
            data = manifest("exchange_pair" if b=="ne" else "neutral_pair",
                            f"ne Ne {b} {b.capitalize()}",[0.]*4)
            data["weight"] = "Born + 2 Re(Born* virtual)"
            for x,y in (("ne",b),("Ne",b.capitalize()),("ne",b.capitalize()),("Ne",b)):
                for beam in ([x,y],[y,x]):
                    for daughter in ([x,y],[y,x]):
                        result = order.reorder(data,beam+daughter)
                        if b=="ne" and x!=y:
                            self.assertNotIn("nu_pair_sign",result.get("finite_order",{}))
                            continue
                        self.assertEqual(result["finite_order"],dict(source=data["legs"],
                            method="neutral_transfer",like=x.islower()==y.islower(),
                            nu_pair_sign=1 if beam==daughter else -1))
            with self.assertRaises(ValueError):
                order.reorder(data,["ne",b,"Ne",b])

    def test_gluon_transfer(self):
        for field in ("e","m","l"):
            source = manifest("gluon_lepton",f"G G {field} {field.upper()}",[0.,0.,1.,1.])
            for charge in (field,field.upper()):
                for beam in (["G",charge],[charge,"G"]):
                    for daughter in (["G",charge],[charge,"G"]):
                        data = order.reorder(source,beam+daughter)
                        self.assertEqual(data["masses"],[float(x!="G") for x in beam+daughter])
                        self.assertEqual(data["finite_order"],dict(source=source["legs"],
                            method="spacelike",gluon_cosine_sign=1 if beam==daughter else -1))
                with self.assertRaises(ValueError):
                    order.reorder(source,["G",charge,"G",charge.swapcase()])

    def test_spacelike_gluon_boson(self):
        masses = {"A":0., "G":0., "Z":91., "h":125., "W+":80., "W-":80.}
        pairs = [(x,y) for x in "AZh" for y in "AZh"]+[("W+","W+"),("W-","W-")]
        for x,y in pairs:
            source = ["G","G",*sorted([order.CONJUGATE[x],y])]
            data = manifest("gluon_fusion"," ".join(source),[masses[t] for t in source])
            for beam in (["G",x],[x,"G"]):
                for daughter in (["G",y],[y,"G"]):
                    out = order.reorder(data,beam+daughter)
                    self.assertEqual(out["legs"],beam+daughter)
                    self.assertEqual(out["masses"],[masses[t] for t in beam+daughter])
                    self.assertEqual(out["channel"],"G"+x+"G"+y)
                    self.assertEqual(out["finite_order"],dict(source=source,method="gluon_transfer",
                        fusion_cosine_sign=1 if beam.index("G")==daughter.index("G") else -1))
            with self.assertRaises(ValueError):
                order.reorder(data,["G",x,"G","A" if y!="A" else "Z"])

    def test_wrong_region_or_observable(self):
        data = manifest("gluon_fusion", "G G W+ W-", [0.,0.,80.,80.])
        for request in ("G W+ G W-", "G G W+ W+", "W- W+ G", "Q Q G G"):
            with self.assertRaises(ValueError):
                order.reorder(data, request.split())
        for altered in (dict(radiation="massive subtraction"), dict(incoming_count=1),
                        dict(weight="NLO EW inclusive, no QCD"), dict(status="unavailable")):
            with self.assertRaises(ValueError):
                order.reorder(dict(data,**altered), "W- W+ G G".split())


if __name__ == "__main__":
    unittest.main()
