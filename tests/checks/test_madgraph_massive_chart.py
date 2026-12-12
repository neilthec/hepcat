"""Run the generated massive binary128 phase-space bridge without a MadGraph installation."""
from pathlib import Path
import runpy
import subprocess
import tempfile
import unittest


builder = runpy.run_path(str(Path(__file__).resolve().parents[2] / "source/internal/export/madgraph-runtime.py"))

# Capture the actual arguments passed at the MATRIX boundary and compare them
# with the byte buffer that the independent SPINAS evaluator receives.
BRIDGE = """
subroutine matrix_input(p, bytes)
  use iso_c_binding
  implicit none
  real(c_double), intent(in) :: p(4,nlegs)
  integer(c_int8_t), intent(out) :: bytes(64*nlegs)
  bytes = transfer(real(p,kind=16), bytes)
end subroutine
"""

CHECK = """
program test_chart
  use hepcat_com_chart
  implicit none
  integer(c_int8_t) :: mg(64*nlegs), spinas(64*nlegs)
  real(c_double) :: p(4,nlegs), expected(nlegs), delta
  real(kind=16) :: q(4,nlegs), energy, tol, scale_factor, change
  integer :: i
  if (digits(1.0_16) /= 113) error stop 1
  read(*,*) expected
  read(*,*) p
  call matrix_input(p, mg)
  call hepcat_mg_chart_point(p, spinas)
  if (any(mg /= spinas)) error stop 2
  q = reshape(transfer(spinas, [0.0_16]), shape(q))
  if (.not. all(ieee_is_finite(q)) .or. any(q(1,:) <= 0)) error stop 3
  if (q(4,1) /= p(4,1) .or. q(4,2) /= -q(4,1)) error stop 4
  energy = sum(q(1,1:2))
  tol = 64*epsilon(1.0_16)*energy
  if (maxval(abs(sum(q(:,1:2),dim=2) - sum(q(:,3:),dim=2))) > tol) error stop 5
  do i=1,nlegs
    if (abs(q(1,i)**2-sum(q(2:4,i)**2)-real(expected(i),16)**2) > tol*energy) error stop 6
  enddo
  ! A common scale preserves all independent outgoing directions and ratios.
  scale_factor = q(2,3)/p(2,3)
  if (maxval(abs(q(2:4,3:nlegs-1)-scale_factor*p(2:4,3:nlegs-1))) > tol) error stop 7
  delta = hepcat_mg_chart_delta()
  if (.not. (delta > 0 .and. delta <= 16*epsilon(1.0_c_double))) error stop 8
  change = maxval(abs(q - real(p,16))) / maxval(q(1,1:2))
  if (abs(change - delta) > 4*spacing(delta)) error stop 11
  ! Derived masses must agree up to input rounding. A rejected change
  ! must not corrupt the mass array used by the next replay.
  if (hepcat_mg_set_masses(transfer(original*1.01_16, mg(1:16*nlegs))) == 0) error stop 12
  if (any(m /= original)) error stop 13
  if (hepcat_mg_set_masses(transfer(original*(1.0_16+1.e-17_16), mg(1:16*nlegs))) /= 0) error stop 14
  if (all(m == original)) error stop 15
  q = chart_point(p)
  if (.not. all(ieee_is_finite(q))) error stop 16
  do i=1,nlegs
    if (abs(q(1,i)**2-sum(q(2:4,i)**2)-m(i)**2) > tol*energy) error stop 17
  enddo
  p(1,nlegs) = p(1,nlegs) + 1.e-6_c_double
  q = chart_point(p)
  if (.not. all(ieee_is_nan(q))) error stop 9
  p(1,nlegs) = ieee_value(0.0_c_double, ieee_quiet_nan)
  q = chart_point(p)
  if (.not. all(ieee_is_nan(q))) error stop 10
end program
"""


class MassiveChartTests(unittest.TestCase):
    def test_invalid_masses(self):
        for masses in ([1, 1, 1], [1, 1, 0, -1], [1, float("inf"), 0, 1], [1, 1, float("nan"), 0]):
            with self.subTest(masses=masses), self.assertRaises(ValueError):
                builder["massive_com_chart"](BRIDGE, masses)

    def check_point(self, masses, momenta):
        try:
            compiler = builder["find_compiler"](None)
        except builder["ValidationSetupError"] as error:
            self.skipTest(str(error))
        probe = subprocess.run([compiler, "-x", "f95", "-fsyntax-only", "-"],
                               input="real(kind=16) :: x\nend\n", text=True, capture_output=True)
        if probe.returncode:
            self.skipTest("Fortran binary128 is unavailable")
        data = "\n".join(" ".join(map(str, row)) for row in [masses, *momenta]) + "\n"
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "chart.f90"
            source.write_text(builder["massive_com_chart"](BRIDGE, masses) + CHECK)
            binary = Path(tmp) / "chart"
            subprocess.run([compiler, "-o", binary, source], cwd=tmp, check=True)
            subprocess.run([binary], input=data, text=True, cwd=tmp, check=True)

    def test_unequal_beams_and_mixed_outgoing_masses(self):
        self.check_point([3, 0, 0, 3], [
            [58**0.5, 0, 0, 7], [7, 0, 0, -7],
            [7, 4.2, 5.6, 0], [58**0.5, -4.2, -5.6, 0],
        ])

    def test_six_massive_legs(self):
        # First native outlier for Z Z -> W- W+ h h, seed 961813, point 1782.
        self.check_point([91.29214308315318, 91.29214308315318, 80.385, 80.385, 125, 125], [
            [1210.4090330679708, 0, 0, 1206.9613796405522],
            [1210.4090330679708, 0, 0, -1206.9613796405522],
            [723.474385173207, 400.57548836073994, -270.99246322664669, 532.02988710753755],
            [771.03513927748838, 78.165751288174732, 699.44317715693148, -304.47133695937396],
            [471.39102025505628, -443.18873032937012, -11.515252175403361, -100.17805275348771],
            [454.91752143019033, -35.552509319544669, -416.9354617548816, -127.38049739467594],
        ])


if __name__ == "__main__":
    unittest.main()
