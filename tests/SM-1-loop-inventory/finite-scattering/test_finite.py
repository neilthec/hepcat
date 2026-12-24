"""Structural tests. None of these fixtures count as amplitude comparisons."""
import contextlib
import io
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import reference
import full_grid

from audit import calchep_common_pb, check, check_jacobian, complete, latest, verify_grid, weight
from sector import angles, channels, LIMIT, ZERO, ENERGY


class AuditChecks(unittest.TestCase):
    def test_full_weight_requires_unsuppressed_coherent_sum(self):
        source = """      CALL ML5_0_SLOOPMATRIX_THRES(P,ANS_ML,-1.0D0,PREC,RET)
      CALL PROCESS_MADLOOP_OUTPUT1(P,T_BEFORE,ANS,ANS_ML(1,0),
     $     ANS_ML(2,0),ANS_ML(3,0),PREC,RET)
      IF (MULTI_CHANNEL) THEN
        ANS=ANS*AMP2(ICONFIG)/XTOT
      ENDIF
"""
        log = """Using full amplitude.
Explicitly summing over helicities
Running Configuration Number: 1
"""
        full_grid.verify_driver(source,log,1)
        full_grid.verify_driver(source.replace('ICONFIG','MAPCONFIG(ICONFIG)'),log,1)
        full_grid.verify_driver(source.replace('ICONFIG','SUBDIAG(1)'),log,1)
        config = """      DATA MAPCONFIG(1)/1/
      DATA (IFOREST(I,-1,1),I=1,2)/4,3/
      DATA TPRID(-1,1)/0/
"""
        full_grid.verify_map(config,1)
        with self.assertRaises(RuntimeError):
            full_grid.verify_map(config.replace('4,3','1,3'),1)
        for matrix,run in ((source.replace("ENDIF","").replace("THEN","THEN\n      ENDIF"),log),
                           (source.replace("SLOOPMATRIX_THRES","SLOOPMATRIXHEL_THRES"),log),
                           (source,log.replace("full","suppressed")),
                           (source,log.replace("Number: 1","Number: 11")),
                           (source,log+"No points passed cuts!")):
            with self.assertRaises(RuntimeError):
                full_grid.verify_driver(matrix,run,1)

    def test_coherent_projection(self):
        source = """      PARAMETER (NLOOPFLOWS=1)
      DO J=1,SIZE(LOOPCOLORPROJECTOR(I)%AMPID)
      JAMPL(K,I,SOINDEX)=JAMPL(K,I,SOINDEX)
     $   +PROJ_COEF*AMPL(K,LOOPCOLORPROJECTOR(I)%AMPID(J))
      CALL ML_DO_COMPUTE_INTER_JAMP(RES_CPLX, HEL_MULT, JAMPL, JAMPL)
      TEMP(1) = JAMPL1(1,I,M)*DCONJG(JAMPL2(1,J,N))
"""
        self.assertEqual(full_grid.verify_projection(source,"2 # flow 1\n 1 3 1 1 2 1",2),1)
        for table in ("2 1 3 1 1 2 2","1 1 1 2","2 1 3 1 0 2 1"):
            with self.assertRaises(RuntimeError):
                full_grid.verify_projection(source,table,2)

    def test_channels(self):
        physical = channels()
        self.assertEqual(len(set(physical)), 55)
        self.assertEqual(set(physical[49:]), ZERO)
        self.assertNotIn("A A A h", physical[:49])
        self.assertEqual(sum(weight(t.split())=="loop squared" for t in physical[:49]),34)

    def test_inverse(self):
        for p in channels()[:49]:
            legs = p.split()
            self.assertEqual(weight(legs),weight(legs[2:]+legs[:2]))

    def test_induced_routing(self):
        # Neutrino daughters alone do not imply a Born amplitude.
        # Cover every family without starting any external generators.
        with patch.object(reference,"driver",side_effect=AssertionError("wrong driver")), \
             patch.object(reference,"induced",return_value=[]) as induced:
            for label in channels():
                legs = label.split()
                if weight(legs)=="loop squared":
                    self.assertEqual(list(reference.finite(None,legs,[])),[])
                    induced.assert_called_with(None,legs,[])
            self.assertEqual(induced.call_count,40)

    def test_grid(self):
        pts = [dict(order=n, cosine=z, weight=w, square=1.) for n,z,w in angles()]
        verify_grid(pts)
        for n in (8,16):
            group = [r for r in pts if r["order"]==n]
            self.assertAlmostEqual(sum(r["weight"] for r in group),2*LIMIT)
            self.assertAlmostEqual(sum(r["cosine"]**2*r["weight"] for r in group),2*LIMIT**3/3)
        with self.assertRaises(ValueError):
            verify_grid(pts[1:])
        with self.assertRaises(ValueError):
            verify_grid([pts[1],*pts[1:]])
        with self.assertRaises(ValueError):
            verify_grid([dict(pts[0],square=math.nan),*pts[1:]])

    def test_flux(self):
        # One massive incident particle, two massless daughters.
        mass = ENERGY/2
        value = 389379338./(32*math.pi*(ENERGY**2-mass**2))
        unit = dict(pb=value,weight=.25,square=4.)
        check_jacobian([unit],[mass,0.,0.,0.])
        with self.assertRaises(ValueError):
            check_jacobian([unit],[0.,0.,0.,0.])

    def test_rate_and_confirmation(self):
        # Synthetic constant two-body weight. Exercise the complete comparison,
        # and ensure a follow-up never erases the original discrepancy.
        with tempfile.TemporaryDirectory() as temp, contextlib.redirect_stdout(io.StringIO()):
            paths = [Path(temp)/name/"0" for name in ("host-1","ml-1","me-1","confirm-1")]
            host, grid, native, follow = paths
            for folder in paths:
                folder.mkdir(parents=True)
                (folder/"passed").touch()
            label = channels()[0]
            process = "A A -> A A"
            cross = 2*LIMIT*389379338./(32*math.pi*ENERGY**2)
            data = dict(weight="loop squared", incoming_count=2, status="available",
                        legs=label.split(), widths=0, pdf=False, energy_GeV=ENERGY,
                        abs_cos_max=LIMIT, masses=[0.]*4)
            for i,folder in enumerate((host,native,follow)):
                inputs = dict(data,seed=25+i)
                if folder != host:
                    inputs["run_card"] = dict(iseed=25+i,survey_randinit=28+i)
                (folder/"inputs.json").write_text(json.dumps(inputs))
                hosts = ("n_calchep","MadEvent") if folder==host else ("MG5_aMC",)
                value = cross + (5. if folder==native else 0.)
                (folder/"rates.tsv").write_text(
                    "process\thost\tvalue_pb\terror_pb\tcalls\n"+
                    "".join(f"{process}\t{name}\t{value}\t1\t256\n" for name in hosts))
                if folder != host:
                    (folder/"madloop_status.tsv").write_text(
                        "madloop_calls\tstable\trescued\tstability_unknown\texceptional\n"
                        "64\t54\t10\t0\t0\n")
            header = "order\tcosine\tweight\tsquare\n"
            records = "".join(f"{n}\t{z}\t{w}\t1\n" for n,z,w in angles())
            (host/"finite.tsv").write_text(header+records)
            (grid/"reference.tsv").write_text("process\tpb\t"+header+"".join(
                f"{label}\t{cross*w/(2*LIMIT)}\t{line}\n"
                for (_,_,w),line in zip(angles(),records.splitlines())))
            report,points = check(Path(temp),0,label)
            self.assertEqual(len(points),24)
            self.assertEqual(report["status"],"NATIVE_REVIEW")
            self.assertAlmostEqual(report["confirm_vs_ml"],0.)
            self.assertAlmostEqual(report["native_vs_ml"],5.)
            # A model grid from --build-only may establish point
            # agreement while an integrated survey remains unavailable.
            probe = Path(temp)/"probe-2"
            host.parent.rename(probe)
            partial,points = check(Path(temp),0,label)
            self.assertEqual(len(points),24)
            self.assertEqual(partial["max_relative_diff"],0.)
            self.assertIn("HOST_MISSING",partial["status"])
            self.assertNotIn("n_calchep_pb",partial)
            probe.rename(host.parent)
            # Give the first native run a new label, but keep its original
            # MadEvent card. This is still a replay of the first survey.
            replay = json.loads((native/"inputs.json").read_text())
            (follow/"inputs.json").write_text(json.dumps(dict(replay,seed=27)))
            with self.assertRaisesRegex(ValueError,"run card"):
                check(Path(temp),0,label)
            (follow/"inputs.json").write_text(json.dumps(replay))
            with self.assertRaisesRegex(ValueError,"Correlated"):
                check(Path(temp),0,label)

    def test_constant_unit_conversion(self):
        # A tiny MC error on an isotropic integrand must not amplify the
        # conversion convention into an apparent dynamics discrepancy.
        raw = (389379660., 3.89379660, 200)
        value, error = calchep_common_pb(raw)
        self.assertAlmostEqual(value/389379338., 1.)
        self.assertAlmostEqual(error/value, 1.e-8, places=16)
        self.assertEqual(raw, (389379660., 3.89379660, 200))

    def test_missing_and_stale(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            record,rows = check(root,0,channels()[0])
            self.assertEqual(rows,[])
            self.assertIn("HOST_MISSING",record["status"])
            self.assertIn("MADLOOP_MISSING",record["status"])
            (root/"host-9/0").mkdir(parents=True)
            (root/"host-9/0/passed").touch()
            self.assertTrue(complete(latest(root,"host",0)))
            (root/"host-10/0").mkdir(parents=True)
            self.assertFalse(complete(latest(root,"host",0)))


if __name__=="__main__":
    unittest.main()
