"""Physical-order coverage is distinct from numerical agreement."""
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
import json
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import inverse

from inverse import SOURCES, channels, ZERO, weight, physical_beams
import native_mg
from native_mg import beam_polarizations
from neutral import REGIONS
from host import copy_integration_records
from fusion import PAIRS, scattering, match as fusion_result
from finite_order import CONJUGATE, reorder
from match_inverse import match as inverse_result, check_rates
from fournu import CASES, match as nu_pair_result
from lepton import FIELDS_IN_ORDER, match as lepton_result
from match import match as neutral_result
from match_zero import match as zero_result
from sector import angles
from probe_inverse import (beam_event, energy_event, momenta, null_event, verify_kinematics,
                           verify_points, verify_reduction)
from follow import review


def label(legs):
    return tuple(sorted(legs[:2])+sorted(legs[2:]))


class Crossings(unittest.TestCase):
    def test_inverse_requires_the_probe_before_integration(self):
        legs=next(x for x in SOURCES.values() if weight(x)=='loop squared')
        with tempfile.TemporaryDirectory() as tmp, patch.object(inverse,"HERE",Path(tmp)), \
                patch.object(inverse.subprocess,"run") as run:
            with self.assertRaisesRegex(FileNotFoundError,'inverse[.]f'):
                inverse.run_export(None,legs,legs[2:]+legs[:2],"CPT",123)
            run.assert_not_called()

    def test_worker_limit_reaches_the_exported_program(self):
        legs=next(x for x in SOURCES.values() if weight(x)=='loop squared')
        args=SimpleNamespace(build=Path('b'),spinas='s',calchep='ch',madgraph='mg',ufo='ufo',
                             survey_workers=3,precision='quadruple')
        with patch.object(inverse.subprocess,"run",side_effect=[None,InterruptedError]) as run:
            with self.assertRaises(InterruptedError):
                inverse.run_export(args,legs,legs[2:]+legs[:2],"CPT",123)
        command=run.call_args.args[0]
        self.assertEqual(command[3].name,'run_hosts.py')
        for flag,value in (('--survey-workers','3'),('--precision','quadruple'),
                           ('--native-ufo','ufo'),('--seed','123')):
            self.assertEqual(command[command.index(flag)+1],value)

    def test_compact_native_records_preserve_madgraph_request(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder, saved = Path(tmp)/"integration", Path(tmp)/"saved"
            (folder/"native").mkdir(parents=True)
            records = ("inputs.json", "rates.tsv", "native/inputs.json", "native/rates.tsv",
                       "native/madloop_status.tsv", "native/comparison.tsv", "native/generate.mg5")
            for name in records:
                (folder/name).write_text(name)
            (folder/"native/generate.mg5").write_bytes(b"generate a z > a z [noborn=QED]\r\n")
            (folder/"native/generate.log").write_text("temporary log")
            copy_integration_records(folder, saved)
            for name in records:
                self.assertEqual((saved/name).read_bytes(), (folder/name).read_bytes())
            self.assertFalse((saved/"native/generate.log").exists())

    def test_points_only_records_do_not_imply_a_survey(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder, saved = Path(tmp)/"integration", Path(tmp)/"saved"
            folder.mkdir()
            (folder/"inputs.json").write_text("{}")
            copy_integration_records(folder, saved)
            self.assertEqual(list(saved.iterdir()), [saved/"inputs.json"])

    def test_finite_inventory(self):
        original, inverse, neutral, available, possible = (set() for _ in range(5))
        for i,s in enumerate(channels()):
            if s in ZERO:
                continue
            legs = s.split()
            original.add(label(legs))
            data = dict(legs=legs, masses=[0.]*4, incoming_count=2, status="available",
                        weight=weight(legs), provider="other")
            if set(legs)<=set("AZh") and data["weight"]=="loop squared":
                data["provider"] = "neutral_boson"
            if sorted(legs)==list("ZZhh"):
                data["provider"] = "neutral_elastic"
            if legs[:2]==["G","G"] and legs[2] in ("A","Z","h","W+"):
                data["provider"] = "gluon_fusion"
            if legs[:2]==["G","G"] and legs[2] in ("e","m","l"):
                data["provider"] = "gluon_lepton"
            if legs[0] in ("A","Z","h") and legs[2] in ("ne","nm","nl"):
                data["provider"]="neutrino_boson"
            if legs[0] in ("ne","nm","nl"):
                data["provider"]="exchange_pair" if legs[0]==legs[2] else "neutral_pair"
            if i in SOURCES:
                target = legs[2:]+legs[:2]
                transformed = reorder(data,target)
                self.assertEqual(transformed["finite_order"]["method"],"CPT")
                inverse.add(label(target))
            for x in permutations(legs[:2]+[CONJUGATE[t] for t in legs[2:]]):
                target = x[:2]+tuple(CONJUGATE[t] for t in x[2:])
                possible.add(label(target))
                try:
                    transformed = reorder(data,target)
                except ValueError:
                    continue
                available.add(label(target))
                if transformed.get("finite_order",{}).get("method")=="reconstruct":
                    neutral.add("".join(label(target)))
        self.assertEqual(len(original),49)
        self.assertEqual(len(inverse),43)
        self.assertEqual(sum(weight(v)=="loop squared" for v in SOURCES.values()),33)
        self.assertEqual(neutral,set(REGIONS))
        gluons = {label(["G",x,"G",x]) for x in "eEmMlL"}
        mixed={label([a,n,b,n]) for n in ("ne","nm","nl","Ne","Nm","Nl")
               for a in "AZh" for b in "AZh"}
        fusion = {label(scattering(pair)[1]) for pair in PAIRS}
        self.assertEqual(len(fusion),9)
        neutrinos={label(legs) for _,legs in CASES}
        self.assertEqual(len(neutrinos),18)
        self.assertEqual(available,original|inverse|set(map(tuple,REGIONS))|gluons|mixed|fusion|neutrinos)
        self.assertEqual(available,possible)
        self.assertEqual(len(available),188)

    def test_single_neutrino_beam(self):
        for flavor,sign in (("ne",-1),("Nl",1)):
            legs=["Z",flavor,"A",flavor]
            card=beam_polarizations(legs)
            self.assertEqual(card,{"polbeam2":100*sign})
            source="DATA IDEN/ 6/\nDATA HELAVGFACTOR/6/"
            compiled=f"PB1 = 0\nPB2 = {sign}D+02"
            states=list(product((-1,0,1),(-1,1),(-1,1),(-1,1)))
            table="\n".join(" ".join(map(str,s)) for s in states)
            ids=physical_beams(legs,source,table,card,compiled)
            self.assertEqual(ids,[j for j,s in enumerate(states,1) if s[1]==sign])
            with self.assertRaises(ValueError):
                physical_beams(legs,source,table,card,"PB2 = 0")

    def test_fixed_beams_disable_pdf_defaults_in_both_cards(self):
        for pdf in (' eva = pdlabel ! shared\n', ' eva = pdlabel1\n none = pdlabel2\n'):
            with self.subTest(pdf=pdf), tempfile.TemporaryDirectory() as root:
                args = SimpleNamespace(output=Path(root), precision='quadruple', seed=22879)
                if 'pdlabel1' in pdf:
                    args.native_workers = 3
                proc = args.output/'process'
                cards = proc/'Cards'
                cards.mkdir(parents=True)
                (proc/'SubProcesses').mkdir()
                (proc/'SubProcesses/dummy_fct.f').write_text('dummy_cuts=.true.\n')
                fields = 'lpp1 lpp2 ebeam1 ebeam2 iseed fixed_ren_scale scale nhel use_syst fixed_fac_scale'
                text = '#eva = pdlabel (comment)\n'+pdf+''.join(f' 1 = {k}\n' for k in fields.split())
                paths = (cards/'run_card.dat',cards/'run_card_default.dat')
                for card in paths:
                    card.write_text(text)
                data = dict(energy_GeV=500, abs_cos_max=.8, masses=[80,80,0,0],
                            legs=['W+','W-','G','G'], model={'scale':91.2})
                with patch.object(native_mg, 'configure_model'), patch.object(native_mg, 'match_card_alpha_s'):
                    native_mg.configure_scattering(args,data)
                for card in paths:
                    self.assertIn('#eva = pdlabel (comment)',card.read_text())
                    self.assertEqual(card.read_text().count('none = pdlabel'), pdf.count('= pdlabel'))
                self.assertEqual(data['run_card']['nhel'],0)
                options = (cards/'me5_configuration.txt').read_text()
                if hasattr(args,'native_workers'):
                    self.assertIn('run_mode = 2\nnb_core = 3\n',options)
                    self.assertIn('0 = survey_splitting',paths[0].read_text())
                else:
                    self.assertIn('run_mode = 0\nnb_core = 1\n',options)
                    self.assertNotIn('survey_splitting',paths[0].read_text())
        for invalid in ('', 'eva = pdlabel1\n', 'eva = pdlabel\neva = pdlabel2\n'):
            with self.assertRaises(ValueError):
                native_mg.fixed_beam_labels(invalid)

    def test_compiled_beam_average_is_checked(self):
        card = ("PDLABEL = 'none'\nPDSUBLABEL(1) = 'none'\nPDSUBLABEL(2) = 'none'\n"
                "LPP(1) = 0\nLPP(2) = 0\nPB1 = 0\nPB2 = 0\nEBEAM(1) = 250\nEBEAM(2) = 250\n"
                "SCALE = 91.2\nFIXED_REN_SCALE = .TRUE.\n")
        with tempfile.TemporaryDirectory() as root, patch.object(native_mg,'parameters',return_value={'aS':.1}):
            proc = Path(root)
            (proc/'Source').mkdir()
            (proc/'Source/param_card.inc').write_text('AS = 0.1\nMP__AS = 0.1_16\n')
            data = dict(model={'scale':91.2}, incoming_count=2, legs=['Z','Z','A','A'],
                        run_card={'ebeam1':250,'ebeam2':250})
            def check(text):
                (proc/'Source/run_card.inc').write_text(text)
                native_mg.verify_model_inputs(proc, data)
            check(card)
            for key in ('PDLABEL','PDSUBLABEL(1)','PDSUBLABEL(2)'):
                with self.assertRaisesRegex(ValueError,'beam label'):
                    check(card.replace(key+" = 'none'",key+" = 'eva'"))
            data['legs'] = ['ne','Ne','A','A']
            with self.assertRaisesRegex(ValueError,'PB1'):
                check(card)
            check(card.replace('PB1 = 0','PB1 = -100').replace('PB2 = 0','PB2 = 100'))

    def test_beams(self):
        source = "DATA IDEN/ 8/\nDATA HELAVGFACTOR/4/"
        spins = list(product((-1,1),repeat=4))
        table = "\n".join(" ".join(map(str,r)) for r in spins)
        self.assertEqual(beam_polarizations(["A","A","ne","Ne"]),{})
        for v in ("ne","nm","nl"):
            for pair in ([v,v.capitalize()],[v.capitalize(),v]):
                legs = pair+["A","A"]
                card = beam_polarizations(legs)
                signs = (-1,1) if pair[0]==v else (1,-1)
                compiled = f"PB1 = {signs[0]}D+02\nPB2 = {signs[1]}D+02"
                selected = [i for i,h in enumerate(spins,1) if h[:2]==signs]
                self.assertEqual(physical_beams(legs,source,table,card,compiled),selected)
                with self.assertRaises(ValueError):
                    physical_beams(legs,source,table,card,"PB1 = 0\nPB2 = 0")
                with self.assertRaises(ValueError):
                    physical_beams(legs,source,table+"\n-1 1 1 -1",card,compiled)
                with self.assertRaises(ValueError):
                    physical_beams(legs,source.replace("8","4"),table,card,compiled)
                with self.assertRaises(ValueError):
                    physical_beams(legs,source,table,dict(card,polbeam1=0),compiled)
                legs[3] = "h"
                reduced = "\n".join(" ".join(map(str,(*r[:3],0))) for r in spins[::2])
                self.assertEqual(len(physical_beams(legs,source.replace("8","4"),
                                                    reduced,card,compiled)),2)

    def test_null_grids(self):
        with tempfile.TemporaryDirectory() as tmp:
            index = 49
            folders = [Path(tmp)/run/str(index) for run in ("zero-1","ml-1","inversezero-1")]
            host,ml,inverse = folders
            for f in folders:
                f.mkdir(parents=True)
                (f/"passed").touch()
            suffix = "order\tcosine\tweight\tsquare\n"
            grid = list(angles())
            points = [f"{n}\t{z}\t{w}\t0\n" for n,z,w in grid]
            (host/"finite.tsv").write_text(suffix+"".join(points))
            (ml/"reference.tsv").write_text("process\t"+suffix+"".join(
                "A A A h\t"+p for p in points))
            table = ("index\tprocess\torder\tcosine\tweight\tunpolarized\tmax_spin\tactive_square\n"
                     +"".join(f"49\tA h A A\t{n}\t{z}\t{w}\t0\t0\t0\n" for n,z,w in grid))
            (inverse/"null.tsv").write_text(table)
            self.assertEqual(zero_result(Path(tmp),index)["status"],"ZERO_CHECK")
            (inverse/"null.tsv").write_text(table.replace("A h A A","A A A h"))
            with self.assertRaises(ValueError):
                zero_result(Path(tmp),index)
            (inverse/"null.tsv").write_text(table.replace("\t0\t0\t0\n","\t0\t1e-9\t0\n",1))
            with self.assertRaises(ValueError):
                zero_result(Path(tmp),index)

    def test_direct_grid_is_independent_of_surveys(self):
        grid = [dict(order=n, cosine=z, weight=w, square=2., spinas=2.,
                     single=0., double=0., status=120) for n,z,w in angles()]
        self.assertEqual(verify_points(grid),(0.,0.,0.,"120"))
        with self.assertRaisesRegex(ValueError,"Missing"):
            verify_points(grid[:-1])
        for change in (dict(spinas=1.),dict(spinas=float("nan")),dict(status=420),
                       dict(single=1.e-4),dict(double=float("inf")),dict(square=0.)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                verify_points([dict(grid[0],**change),*grid[1:]])

    def test_direct_precision_is_read_back(self):
        model = dict(scale=91.29214308315318,alpha_s=0.0992879358956919)
        log = """MATCHED    1.11699999999999999E+000    9.12921430831531779E+001
  > MLReductionLib            = 1
  > CTModeRun                 = 4
  > UseLoopFilter             = F
  > HelicityFilterLevel       = 0
  > UseQPIntegrandForCutTools = T
"""
        verify_reduction(log,model)
        verify_reduction(log.replace("= 4","= -1"),model,-1)
        with self.assertRaisesRegex(ValueError,"CTModeRun"):
            verify_reduction(log.replace("= 4","= -1"),model)
        with self.assertRaisesRegex(ValueError,"coupling"):
            verify_reduction(log,dict(model,alpha_s=0.118))

    def test_recheck_does_not_reuse_original_sample(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.assertIsNone(review(root,4,lepton=True))
            (root/"recheck-7"/"4").mkdir(parents=True)
            self.assertIsNone(review(root,4))
            result = review(root,4,lepton=True)
            self.assertEqual(result["process"],"G l -> G l")
            self.assertEqual(result["status"],"INCOMPLETE")
            self.assertEqual(result["follow_job"],"recheck-7")

    def test_null_replay_keeps_angle_and_conservation(self):
        for masses in ([0,0,0,0],[91.,125.,0,91.],[91.,125.,91.,0]):
            for _,z,_ in angles():
                p = null_event(masses,z)
                original = momenta(masses,z)
                self.assertEqual(list(p[:8]),list(original[:8]))
                self.assertEqual(list(p[8::4]),list(original[8::4]))
                self.assertEqual(list(p[11::4]),list(original[11::4]))
                self.assertEqual([p[j]+p[4+j] for j in range(4)],
                                 [p[8+j]+p[12+j] for j in range(4)])
                for k,mass in zip((8,12),masses[2:]):
                    if mass==0:
                        energy,x,y,longitudinal = map(Fraction,p[k:k+4])
                        self.assertLess(abs(energy**2-x**2-y**2-longitudinal**2),
                                        energy**2/Fraction(10**28))
        with self.assertRaisesRegex(ValueError,"massless"):
            null_event([0,0,91.,125.],0.)

    def test_neutral_points_cannot_substitute_for_surveys(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            key = "AZAZ"
            host = root/"angle-1"/key
            ref = root/"reference-2"/key
            table = "process\torder\tcosine\tweight\tsquare\n" + "".join(
                f"{key}\t{n}\t{z}\t{w}\t1\n" for n,z,w in angles())
            for folder,filename in ((host,"host.tsv"),(ref,"reference.tsv")):
                folder.mkdir(parents=True)
                (folder/filename).write_text(table)
                (folder/"passed").touch()
            (host/"inputs.json").write_text(json.dumps(dict(
                legs=list(key),channel=key,finite_order=dict(method="reconstruct"),
                energy_GeV=500.,abs_cos_max=.8,weight=weight(key),incoming_count=2,
                widths=0,pdf=False,status="available")))
            self.assertEqual(neutral_result(root,key,True)["status"],"POINTS_AGREE")
            self.assertEqual(neutral_result(root,key)["status"],"INCOMPLETE")
            for value in ("nan","inf","0","-1"):
                with self.subTest(value=value), self.assertRaises(ValueError):
                    (ref/"reference.tsv").write_text(table.replace("\t1\n","\t"+value+"\n",1))
                    neutral_result(root,key,True)
            (ref/"reference.tsv").write_text(table.replace("AZAZ","AAZZ"))
            with self.assertRaisesRegex(ValueError,"region"):
                neutral_result(root,key,True)

    def test_mixed_beam_exact_totals(self):
        from fractions import Fraction as F
        for masses in ([0,91.29214308315318,0,0],[91.29214308315318,0,0,0]):
            for _,z,_ in angles():
                p = energy_event(masses,z)
                self.assertEqual(abs(p[3]),p[0 if not masses[0] else 4])
                for k in range(4):
                    self.assertEqual(F(p[k])+F(p[k+4]),F(p[k+8])+F(p[k+12]))
                for k in (8,12):
                    shell = F(p[k])**2-sum(F(t)**2 for t in p[k+1:k+4])
                    self.assertLess(abs(shell),F(p[k])**2/F(10**28))
                self.assertLess(abs(p[11]/p[8]-z),3.e-16)
        with self.assertRaisesRegex(ValueError,"beam"):
            energy_event([0,0,0,0],.2)

    def test_recover_null_shell_after_beam_sum(self):
        for masses in ([0,0,0,0],[91.29214308315318]*2+[0,0]):
            table = []
            for n,z,_ in angles():
                p = beam_event(masses,z)
                self.assertLess(abs(p[11]/p[8]-z),3.e-16)
                self.assertEqual(p[11],-p[15])
                for b in (p[3],p[7]):
                    for offset in (8,12):
                        e,x,y,q = p[offset:offset+4]
                        recovered = (b+q)-b
                        self.assertEqual(recovered,q)
                        norm = sum(Fraction(v)**2 for v in (x,y,recovered))
                        self.assertLess(abs(Fraction(e)**2-norm),Fraction(e)**2/Fraction(10**28))
                row = dict(order=n,cosine=z)
                row.update({f"p{i+1}_{key}":p[4*i+j] for i in range(4)
                            for j,key in enumerate("Exyz")})
                table.append(row)
            verify_kinematics(table,masses,beam_event)
            with self.assertRaisesRegex(ValueError,"momentum"):
                verify_kinematics(table,masses,null_event)

    def test_unresolved_native_survey(self):
        import contextlib
        import io
        import math
        from sector import ENERGY, LIMIT

        # Constant weight on the physical grid. A small pull alone is insufficient.
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            h = Path(tmp)
            native = h/"native"
            native.mkdir()
            legs = ["A"]*4
            process = "A A -> A A"
            data = dict(weight="loop squared", incoming_count=2, status="available",
                        legs=legs, widths=0, pdf=False, energy_GeV=ENERGY,
                        abs_cos_max=LIMIT, masses=[0.]*4, seed=26)
            cross = 2*LIMIT*389379338./(32*math.pi*ENERGY**2)
            (h/"inputs.json").write_text(json.dumps(data))
            (native/"inputs.json").write_text(json.dumps(dict(
                data, seed=27, run_card=dict(iseed=27, survey_randinit=30))))
            (native/"madloop_status.tsv").write_text(
                "madloop_calls\tstable\trescued\tstability_unknown\texceptional\n64\t63\t1\t0\t0\n")
            header = "process\thost\tvalue_pb\terror_pb\tcalls\n"
            (h/"rates.tsv").write_text(header+"".join(
                f"{process}\t{name}\t{cross}\t1\t256\n" for name in ("MadEvent","n_calchep")))
            table = "process\torder\tcosine\tweight\tsquare\n"+"".join(
                f"AAAA\t{n}\t{z}\t{w}\t1\n" for n,z,w in angles())
            for filename in ("host.tsv","reference.tsv"):
                (h/filename).write_text(table)
            for err,status in ((cross*2,"RATE_REVIEW"), (1.,"PASS")):
                (native/"rates.tsv").write_text(
                    header+f"{process}\tMG5_aMC\t{cross}\t{err}\t256\n")
                checked = check_rates(dict(process=process),h,legs,data,h/"reference.tsv",True)
                self.assertEqual(checked["status"],status)

            # An isotropic mapped integral can give zero observed variance.
            raw = cross*389379660./389379338.
            def survey(value):
                (h/"rates.tsv").write_text(
                    header+f"{process}\tn_calchep\t{value}\t0\t256\n"
                    f"{process}\tMadEvent\t{cross}\t1\t256\n")
                return check_rates(dict(process=process),h,legs,data,h/"reference.tsv",True)
            flat = survey(raw)
            self.assertEqual((flat["status"],flat["ch_error_pb"],flat["constant_points"]),
                             ("PASS",0.,24))
            self.assertNotIn("ch_common_pull",flat)
            self.assertNotIn("ch_pull",flat)
            self.assertIn("ch_native_pull",flat)
            with self.assertRaisesRegex(ValueError,"constant integral"):
                survey(cross)
            for filename in ("host.tsv","reference.tsv"):
                (h/filename).write_text(table.replace("\t1\n","\t1.00000001\n",1))
                with self.assertRaisesRegex(ValueError,"constant"):
                    survey(raw)
                (h/filename).write_text(table)

    def test_no_implicit_pass(self):
        with tempfile.TemporaryDirectory() as tmp:
            for f,keys in ((inverse_result,SOURCES),(neutral_result,REGIONS),
                           (fusion_result,range(len(PAIRS))),(zero_result,range(49,55)),
                           (nu_pair_result,range(len(CASES))),(lepton_result,range(len(FIELDS_IN_ORDER)))):
                for k in keys:
                    self.assertEqual(f(Path(tmp),k)["status"],"INCOMPLETE")


if __name__=="__main__":
    unittest.main()
