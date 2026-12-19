"""Cheap checks of the shared integrator and MadEvent multi-channel hook."""
import math
from pathlib import Path
import random
import runpy
import shutil
import subprocess
import tempfile
import unittest

import shared
import calchep
import madgraph


class IntegrationTest(unittest.TestCase):
    def test_native_leg_order(self):
        base = "#Cuts\nT(a)\nUdr(a,l)\n#Vegas_calls 100000x6 200000x6\n#END\n"
        generated = calchep.sampling_order(base, "eEEeEeA")
        self.assertIn("12 -> 7 , 3456\n3456 -> 4 , 356", generated)
        native = calchep.native_card(generated, "eEAeeEE")
        self.assertIn("12 -> 3 , 4567\n4567 -> 4 , 567\n567 -> 6 , 57", native)
        self.assertEqual(native.count("#Kinematical_scheme"), 1)
        self.assertEqual(calchep.native_card(native, "eEEeEeA"), generated)
        self.assertEqual(calchep.native_card(base, "eEAeeEE"), base)
        self.assertEqual(native.split("#Kinematical_scheme")[0], base.split("#END")[0])

    def test_survey_completion(self):
        card = "5000 5 3 ! points\n0.01\n2\n1\n0\n1"
        log = "".join(f" Iteration {i} Mean: 1.0\n" for i in range(1,4))
        log += " Finished due to accuracy\n Accumulated results: 1.0\n Status 1E-02 4 5\n"
        madgraph.check_survey_steps(card, log, 3)
        for changed in ("Iteration 2", "Finished due to accuracy", "Status", "Accumulated results:"):
            with self.assertRaises(ValueError):
                madgraph.check_survey_steps(card, log.replace(changed, ""), 3)
        with self.assertRaises(ValueError):
            madgraph.check_survey_steps(card.replace("5000", "100"), log, 3)

    def test_all_particles_and_pairs(self):
        session = """#Initial_state
inP1=500 inP2=500
StrFun1="OFF"
StrFun2="OFF"
#Composites
a | A |
l | E, e |
====
#Cuts
| T(a) | 10 | |
| T(l) | 10 | |
| Y(a) | -2.5 | 2.5 |
| Y(l) | -2.5 | 2.5 |
| J(a,a) | 0.4 | |
| Udr(a,l) | 0.4 | |
| Udr(l,l) | 0.4 | |
====
"""
        for order in ("eEeEAA", "eEAAeE"):
            calchep.verify_cuts(session, order, require_aliases=True)
            for old, new in [("E, e", "e"), ("Udr(a,l)", "Udr3_5"), ("J(a,a)", "J(3,4)"),
                             ("T(a)", "T(3)"), ("0.4", "0.3")]:
                with self.assertRaises(ValueError):
                    calchep.verify_cuts(session.replace(old, new), order, require_aliases=True)

    def test_phase_space(self):
        rng = random.Random(61218)
        for tag in shared.FAMILIES:
            n,k = map(int,tag.split("-"))
            for _ in range(600):
                point = shared.event(n,k,rng)
                if point:
                    break
            self.assertIsNotNone(point,tag)
            momenta,weight = point
            self.assertTrue(0 < weight < math.inf)
            for j in range(4):
                residual = sum(p[j] for p in momenta[:2])-sum(p[j] for p in momenta[2:])
                self.assertLess(abs(residual),2e-10)
            for i,(e,x,y,z) in enumerate(momenta):
                self.assertAlmostEqual(e*e-x*x-y*y-z*z,shared.M**2 if i<2*k else 0,delta=5e-10)
                if i>=2:
                    self.assertGreaterEqual(math.hypot(x,y),shared.PT)
                    self.assertLessEqual(abs(math.atanh(z/e)),shared.Y)
                    for E,X,Y,Z in momenta[2:i]:
                        delta = math.hypot(math.atanh(z/e)-math.atanh(Z/E),
                                           math.atan2(x*Y-y*X,x*X+y*Y))
                        self.assertGreaterEqual(delta,shared.DR)

    def test_two_body_volume_and_flux(self):
        # Analytic massless two-body phase space with |y| <= 2.5. At 1 TeV
        # this cut already requires pT > 10 GeV.
        rng = random.Random(61219)
        points = [shared.event(4,1,rng) for _ in range(20000)]
        mu,err = shared.stats([p[1] for p in points if p],len(points))
        exact = (math.tanh(shared.Y)/(8*math.pi))*shared.PB/(4*shared.W*shared.PZ)
        self.assertLess(abs(mu-exact),4*err)
        self.assertEqual(shared.stats([2.],2),(1.,1.))

    def test_madevent_event_permutations(self):
        runtime = runpy.run_path(str(Path(__file__).resolve().parents[2] /
                                      "source/internal/export/madevent-runtime.py"))
        adjust = runtime["size_event_permutations"]
        shared.ROOT.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=shared.ROOT) as folder:
            root = Path(folder)
            sub = root/"SubProcesses"/"P1"
            sub.mkdir(parents=True)
            (root/"Source").mkdir()
            swap = sub/"symswap.inc"
            info = root/"Source"/"lhe_event_infos.inc"
            mothers = root/"SubProcesses"/"addmothers.f"
            template = root/"template.f"
            original = "      integer isym(nexternal,99), jsym\n"
            template.write_text(original)
            info.write_text(original)
            mothers.symlink_to(template)
            for count in (1,24,99,120,720,5040):
                swap.write_text(f"      DATA NSYM/{count}/\n")
                adjust(root)
                expected = original.replace("99", str(max(count,99)))
                self.assertEqual(info.read_text(), expected)
                self.assertEqual(mothers.read_text(), expected)
                self.assertEqual(template.read_text(), original)
                self.assertEqual(mothers.is_symlink(), count<=99)
                if count == 120 and shutil.which("gfortran"):
                    import itertools
                    with swap.open("w") as f:
                        for i,perm in enumerate(itertools.permutations(range(3,8)),1):
                            data = ",".join(map(str,perm))
                            f.write(f"      DATA (ISYM(I,{i}),I=1,NEXTERNAL)/1,2,{data}/\n")
                        f.write(f"      DATA NSYM/{count}/\n")
                    driver = root/"test.f"
                    driver.write_text("""      program test
      implicit none
      integer, parameter :: nexternal=7
      integer i,nsym
      include 'Source/lhe_event_infos.inc'
      include 'SubProcesses/P1/symswap.inc'
      call check(isym,nsym)
      end
      subroutine check(isym,n)
      implicit none
      integer, parameter :: nexternal=7
      integer n
      include 'SubProcesses/addmothers.f'
      if (n.ne.120.or.isym(3,n).ne.7.or.isym(7,n).ne.3) stop 1
      end
""")
                    subprocess.run(["gfortran","-fcheck=bounds","test.f","-o","test"],cwd=root,check=True)
                    subprocess.run([root/"test"],cwd=root,check=True)
            swap.write_text("      DATA NSYM/1/\n")
            adjust(root)
            self.assertEqual(info.read_text(), expected)

    def test_madevent_weights(self):
        runtime = runpy.run_path(str(Path(__file__).resolve().parents[2] /
                                      "source/internal/export/madevent-runtime.py"))
        hook = runtime["channel_weight_hook"]
        self.assertEqual(hook("unsupported"),"unsupported")
        # Single amplitude, three channels whose representative diagram numbers
        # are non-contiguous. Check that their weights sum to exactly one and
        # that zero, overflowing and invalid weights revert to equal sharing.
        body = """      subroutine partition(ANS,ICONFIG,P)
      implicit none
      INCLUDE 'run.inc'
      integer i,ndiags,iconfig,mapconfig(0:3)
      parameter(ndiags=5)
      logical multi_channel
      REAL*8 T,MATRIX
      real*8 ans,p(3),amp2(5),xtot
      data mapconfig /3,1,3,5/
      multi_channel=.true.
      amp2=0d0
      amp2(mapconfig(1:3))=ans
      IF (MULTI_CHANNEL) THEN
        XTOT=0D0
        DO I=1,NDIAGS
          XTOT=XTOT+AMP2(I)
        ENDDO
        ANS=ANS*AMP2(MAPCONFIG(ICONFIG))/XTOT
      ENDIF
      end
"""
        patched = hook(body)
        self.assertIn("GET_CHANNEL_CUT(P,I)",patched)
        self.assertEqual(hook(patched),patched)
        if not shutil.which("gfortran"):
            self.skipTest("gfortran unavailable")
        main = """      real*8 function get_channel_cut(p,i)
      real*8 p(3)
      integer i
      get_channel_cut=p(i)
      end
      program test
      use ieee_arithmetic
      implicit none
      INCLUDE 'run.inc'
      integer i,j
      real*8 p(3),ans(3),expected(3)
      do j=1,6
        sde_strat=2
        p=(/1d0,2d0,3d0/)
        expected=2d0
        if (j.eq.1) sde_strat=1
        if (j.eq.2) expected=p
        if (j.eq.3) p=0d0
        if (j.eq.4) p(1)=-1d0
        if (j.eq.5) p(2)=ieee_value(1d0,ieee_positive_inf)
        if (j.eq.6) p(3)=ieee_value(1d0,ieee_quiet_nan)
        ans=6d0
        do i=1,3
          call partition(ans(i),i,p)
        enddo
        if (.not.all(abs(ans-expected).lt.1d-14)) stop 1
      enddo
      end
"""
        shared.ROOT.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=shared.ROOT) as tmp:
            path=Path(tmp)
            (path/"run.inc").write_text("      integer sde_strat\n      common /strat/ sde_strat\n")
            (path/"test.f").write_text(patched+main)
            subprocess.run(["gfortran","-ffixed-line-length-none","test.f","-o","test"],cwd=path,check=True)
            subprocess.run([path/"test"],cwd=path,check=True)


if __name__=="__main__":
    unittest.main()
