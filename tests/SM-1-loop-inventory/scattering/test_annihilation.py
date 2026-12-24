"""Check native inverse metadata, including inactive spins and indistinguishable photons."""
from collections import Counter
from pathlib import Path
import runpy
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
validation = runpy.run_path(str(HERE/"annihilation-fks.py"))


class Annihilation(unittest.TestCase):
    def test_direct_grid_order_and_precision(self):
        import coverage_report as cov
        probe = runpy.run_path(str(HERE/'annihilation-direct.py'))
        req = validation['Request'](6)
        self.assertEqual(req.name,'e E -> A A')
        # Initialization calls do not produce a row, and the final photons
        # carry a native symmetry divisor of two.
        log = ('ANGLERESULT 2 3 4 0\nANGLERESULT 4 1 2 0\n'
               'ANGLEROW 1 329 -100 91.292\n')
        self.assertEqual(probe['parse'](log, [.4], req, True), [[8.,2.,4.,329,100.,91.292]])
        with self.assertRaises(ValueError):
            probe['parse'](log.replace('329','419'),[.4],req,True)

        def fresh():
            record=dict(index=3,process=req.name,status='compared',angles=4,real_count=6,
                        max_virtual_over_born=0.,max_real_relative=0.,max_pole_over_born=0.)
            items={cov.identity(req.name):dict(category='other crossing',point='pending')}
            cov.annihilation_points(items,[record])
            return items
        rows=[dict(index=3,process=req.name,cosine=c,QED_code=329,spinas_born=8.,
                   native_born=8.,born_error=0.,spinas_virtual=4.,native_virtual=4.,
                   virtual_error=0.,spinas_pole=2.,native_pole=2.,pole_error=0.)
              for c in (-.6,-.2,.2,.6)]
        values=fresh()
        cov.direct_annihilation(values,rows)
        self.assertEqual(values[cov.identity(req.name)]['point'],'compared')
        self.assertEqual(values[cov.identity(req.name)]['direct_annihilation_points'],4)
        for change in (dict(QED_code=211),dict(cosine=.6),dict(spinas_born=9.),
                       dict(process='A A -> e E'),dict(QCD_code=329)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                cov.direct_annihilation(fresh(),[dict(rows[0],**change)]+rows[1:])
        values=fresh()
        rows[1].update(spinas_virtual=4.5,virtual_error=.0625)
        cov.direct_annihilation(values,rows)
        self.assertEqual(values[cov.identity(req.name)]['point'],'review')

    def test_orders_and_slots(self):
        tasks = validation["TASKS"]
        self.assertEqual(len(tasks),162)
        requests = [validation["Request"](i) for i in range(len(tasks))]
        self.assertEqual(len({(r.name,r.order) for r in requests}),162)
        self.assertEqual(Counter(r.name for r in requests if r.keep_born),
                         Counter({r.name:1 for r in requests}))
        self.assertEqual(Counter(r.factor for r in requests),Counter({1:141,2:18,4:3}))
        for r in requests:
            self.assertIn(r.sectors,(2,3,4))
            self.assertEqual(bool(r.emitters),r.beam_map is not None)
            if r.order=="QCD":
                self.assertEqual(r.sectors,2)
                self.assertEqual(r.emitters,2)
            self.assertEqual(r.vector_count,r.name.split().count("A")+1)

    def test_recombination_disabled(self):
        with tempfile.TemporaryDirectory() as tmp:
            project = Path(tmp)
            (project/"Cards").mkdir()
            card = project/"Cards/run_card.dat"
            card.write_text(" True = lepphreco ! enable\n True = quarkphreco\n 0 = ptgmin\n")
            validation["no_recombination"](project)
            self.assertEqual(card.read_text()," False = lepphreco ! enable\n False = quarkphreco\n 0 = ptgmin\n")
            card.write_text(" True = lepphreco\n")
            with self.assertRaises(ValueError):
                validation["no_recombination"](project)

    def test_radiation_poles(self):
        # A final photon may be either hard or unresolved. Both massive
        # beam vectors and each distinct photon slot must be present.
        native = validation["fks"].native
        with tempfile.TemporaryDirectory() as tmp:
            project = Path(tmp)
            sub = project/"SubProcesses/P0_probe"
            sub.mkdir(parents=True)
            source = project/"Source/DHELAS"
            source.mkdir(parents=True)
            file = sub/"matrix_1.f"
            for k in (1,2):
                (source/f"FFV1_{k}.f").write_text(
                    f"      SUBROUTINE FFV1_{k}(V)\n      IMPLICIT NONE\n"
                    f"      DENOM = COUP/(M{k} -CI)\n      F{k}(5)=0\n")
            lines = ["      CALL IXXXXX(P(0,1),ME,NHEL(1),+1*IC(1),W(1,1))\n",
                     "      CALL OXXXXX(P(0,2),ME,NHEL(2),-1*IC(2),W(1,2))\n"]
            for v in (3,4,5):
                lines.append(f"      CALL VXXXXX(P(0,{v}),ZERO,NHEL({v}),+1*IC({v}),W(1,{v}))\n")
                for leg in (1,2):
                    lines.append(f"      CALL FFV1_{leg}(W(1,{leg}),W(1,{v}),GC,ME,ZERO,W(1,8))\n")
            for count in (1,2,3):
                file.write_text("".join(lines[:2+count*3]))
                native.stable_radiation(project,incoming=True,multiplicity=count)
                self.assertEqual(file.read_text().count("CALL EXT_FFV1_"),2*count)
            file.write_text("".join(lines[:-1]+[lines[-2]]))
            with self.assertRaises(ValueError):
                native.stable_radiation(project,incoming=True,multiplicity=3)
