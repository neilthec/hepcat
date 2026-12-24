"""Reverse boson-pair integrations. No numerical result is assumed."""
from collections import Counter
import csv
from copy import deepcopy
from itertools import product
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"csource/sm_loop_hosts"))
sys.path.insert(0,str(ROOT/"tests/SM-1-loop-inventory/scattering"))
from annihilation import catalog, conjugate
import boson_inverse
from nlo_reference import annihilation_grid
from sm_measurement import check_transfers, check_jet_transfers

MASS = dict(G=0., A=0., Z=80.385/(1-.474**2)**.5, h=125., e=.0005, m=.105, l=1.777,
            ne=0., nm=0., nl=0., u=.00216, d=.0047, c=1.3, s=.095, b=4.2, t=172.5)
MASS.update({"W+":80.385, "W-":80.385})


def mass(x):
    return MASS[x] if x in MASS else MASS[x.lower()]


def charge(x):
    if x in ("A","Z","h","G") or x.lower().startswith("n"):
        return 0
    if x.startswith("W"):
        return 3 if x=="W+" else -3
    base = 2 if x.lower() in "uct" else -1 if x.lower() in "dsb" else -3
    return base if x.islower() else -base


def outgoing(labels):
    return [charge(x)*(1 if i>=2 else -1) for i,x in enumerate(labels)]


def manifest(labels):
    return dict(legs=labels,status="available",incoming_count=2,provider="boson_pair",
                radiation="massive subtraction",masses=list(map(mass,labels)),
                outgoing_charge_thirds=outgoing(labels))


class BosonInverse(unittest.TestCase):
    def test_full_inventory(self):
        counts = Counter()
        for _,source,target in catalog().values():
            original = manifest(source)
            saved = deepcopy(original)
            counts[target[0] in set("udcsbt")] += 1
            for incoming,final in product((1,-1),repeat=2):
                legs = target[:2][::incoming]+target[2:][::final]
                data = boson_inverse.reorder(original,legs)
                self.assertEqual(data["legs"],legs)
                self.assertEqual(data["masses"],list(map(mass,legs)))
                self.assertEqual(data["outgoing_charge_thirds"],outgoing(legs))
                self.assertEqual(sum(data["outgoing_charge_thirds"]),0)
                info = data["boson_inverse"]
                a = 1 if conjugate(legs[0])==source[2] else -1
                b = 1 if conjugate(legs[2])==source[0] else -1
                self.assertEqual(info["virtual_cosine_sign"],a*b)
                states = 36 if legs[0].lower() in set("udcsbt") else (
                    4//2**sum(x.lower().startswith("n") for x in legs[:2]))
                self.assertEqual(info["beam_states"],states)
                boson = {"A":2,"h":1,"W+":3,"W-":3,"Z":3}
                self.assertEqual(info["source_states"],boson[source[0]]*boson[source[1]])
                boson_inverse.check_photon_cut(data,500.,.04)
                check_transfers(500.,.8,.04,data["masses"])
                with self.assertRaises(ValueError):
                    boson_inverse.reorder(data,source)
            self.assertEqual(original,saved)
        self.assertEqual(counts,Counter({True:60,False:42}))

    def test_inverse_gluon_jets(self):
        import runpy
        folder=ROOT/"tests/SM-1-loop-inventory/scattering/gluon-jets"
        rows=list(runpy.run_path(str(folder/"jet_channels.py"))["channels"]())
        self.assertEqual(len(set(rows)),90)
        count=0
        for legs in rows:
            check_jet_transfers(legs,list(map(mass,legs)),500.,.8,.04,10.)
            if legs[0].lower() not in tuple("udscbt"):
                continue
            count+=1
            q,r,v,w=legs
            a,b=map(boson_inverse.conjugate,(v,w))
            pair=[q,r] if q.islower() else [r,q]
            if a=="W-":
                pair.reverse()
            source=[a,b,*map(boson_inverse.conjugate,reversed(pair))]
            original=dict(manifest(source),provider="gluon_quark",channel=a+b)
            for direct,final in product((1,-1),repeat=2):
                target=list(legs[:2][::direct]+legs[2:][::final])
                data=boson_inverse.reorder(original,target)
                self.assertEqual(data["outgoing_charge_thirds"],outgoing(target))
                mapping=data["boson_inverse"]
                self.assertEqual(mapping["beam_states"],36)
                self.assertEqual(sorted(mapping["indices"]),list(range(4)))
                self.assertEqual(mapping["source_states"],boson_inverse.states(a)*boson_inverse.states(b))
                self.assertEqual(data["masses"],list(map(mass,target)))
                check_transfers(500.,.8,.04,data["masses"])
            with self.assertRaises(ValueError):
                boson_inverse.reorder(dict(original,channel=a+"_"+b),legs)
        self.assertEqual(count,30)
        with self.assertRaises(ValueError):
            check_jet_transfers(['Z','u','G','u'],[91.,.002,0.,.002],500.,.8,.04,200.)

    def test_photon_and_beam_restrictions(self):
        base = manifest(["A","A","e","E"])
        data = boson_inverse.reorder(base,["e","E","A","A"])
        with self.assertRaises(ValueError):
            boson_inverse.check_photon_cut(data,500.,.5)
        for legs in ("e E A Z","e A e A","W+ W- e E","m M A A"):
            with self.assertRaises(ValueError):
                boson_inverse.reorder(base,legs.split())
        with self.assertRaises(ValueError):
            boson_inverse.reorder(dict(base,radiation=None),data["legs"])

    def test_reverse_grid(self):
        data = boson_inverse.reorder(manifest(["A","Z","b","B"]),["b","B","A","Z"])
        # Perturb SPINAS metadata. MadLoop has to use its own transformation.
        data["boson_inverse"].update(source_states=77,beam_states=1,virtual_cosine_sign=1)
        with TemporaryDirectory() as folder:
            path = Path(folder)/"virtual.csv"
            source = ("process,field,energy,cosine,mu,born,ew_single,ew_finite,qcd_single,qcd_finite\n"
                      "AZ,b,500,-.4,91,12,6,3,9,18\nAZ,b,500,.3,91,24,12,6,18,36\n")
            path.write_text(source)
            out = path.parent/"reference"
            annihilation_grid(data,path.parent,out)
            self.assertEqual((out/"source-virtual.csv").read_text(),source)
            with path.open() as stream:
                a,b = csv.DictReader(stream)
            self.assertEqual((a["process"],b["field"]),("bB","AZ"))
            self.assertEqual([float(r["cosine"]) for r in (a,b)],[-.3,.4])
            self.assertEqual([float(a[x]) for x in
                              ("born","ew_single","ew_finite","qcd_single","qcd_finite")],
                             [4.,2.,1.,3.,6.])
            self.assertAlmostEqual(float(a["color12"]),-16./3)
            self.assertEqual(float(a["color34"]),0.)
