"""Check deterministic angular integration of the SPINAS event callback."""
import importlib.util
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch


HOSTS = Path(__file__).resolve().parents[2]/'csource/sm_loop_hosts'
spec = importlib.util.spec_from_file_location('sm_angular', HOSTS/'angular.py')
angular = importlib.util.module_from_spec(spec)
spec.loader.exec_module(angular)


def inputs(**changes):
    data = dict(status='available', incoming_count=2, legs=['a', 'b', 'c', 'd'],
                pdf=False, widths=0, weight='loop squared', masses=[0., 0., 0., 0.],
                energy_GeV=10., abs_cos_max=.8)
    data.update(changes)
    return data


def massless(weight, data=None, **settings):
    def event(p):
        return weight(p[11]/5.)
    with patch.object(angular.ctypes, 'CDLL', return_value=SimpleNamespace(hc_event=event)):
        return angular.integrate('test', data or inputs(), **settings)


class AngularQuadrature(unittest.TestCase):
    def test_polynomial_exactness(self):
        for n in (2, 3, 8, 15, 16, 32, 64, 128):
            grid = list(angular._legendre(n))
            self.assertEqual(len(grid), n)
            self.assertTrue(all(abs(x) < 1 and w > 0 for x, w in grid))
            for power in range(2*n):
                moment = math.fsum(w*x**power for x, w in grid)
                self.assertAlmostEqual(moment, 0 if power % 2 else 2/(power+1), places=13)

    def test_signed_cancellation_and_negative_rate(self):
        data = inputs(weight='Born + 2 Re(Born* virtual)', sampling='coherent-minus-loop')
        zero = massless(lambda z: z, data)
        self.assertTrue(zero['converged'])
        self.assertEqual(zero['value_pb'], 0.)
        self.assertEqual(zero['calls'], 24)
        self.assertEqual(zero['order'], 16)
        negative = massless(lambda z: z-1, data)
        expected = -1.6*389379338/(32*math.pi*100.)
        self.assertAlmostEqual(negative['value_pb']/expected, 1., places=13)
        self.assertTrue(negative['converged'])

    def test_refinement_and_cap(self):
        # Exact integral of 1/(1-z)^2 from -c to c is 2c/(1-c^2).
        def weight(z):
            return 1/(1-z)**2
        expected = 389379338/(32*math.pi*100.) * 1.6/(1-.8**2)
        coarse = massless(weight, order=4, max_order=8, rtol=1.e-10)
        self.assertFalse(coarse['converged'])
        self.assertGreater(coarse['difference_pb'], 1.e-10*abs(coarse['value_pb']))
        fine = massless(weight, order=4, rtol=1.e-10)
        self.assertTrue(fine['converged'])
        self.assertAlmostEqual(fine['value_pb']/expected, 1., places=12)
        self.assertEqual(fine['history'][:2], coarse['history'])
        self.assertEqual(fine['calls'], sum(h['order'] for h in fine['history']))
        relaxed = massless(weight, order=4, rtol=0., atol_pb=coarse['difference_pb']*2)
        self.assertTrue(relaxed['converged'])
        self.assertEqual(relaxed['order'], 8)

    def test_zero_samples_do_not_prove_a_zero(self):
        # A narrow region can be missed even by two consecutive grids.
        result = massless(lambda z: float(abs(z) > .799), order=4, max_order=8)
        self.assertFalse(result['converged'])
        self.assertEqual(result['difference_pb'], 0.)
        self.assertEqual([h['nonzero_calls'] for h in result['history']], [0, 0])

    def test_bad_samples(self):
        for value in (math.inf, math.nan, -1.):
            with self.subTest(value=value), self.assertRaises(ValueError):
                massless(lambda z: value)

    def test_reject_unsupported_project_and_kinematics(self):
        for changes in (dict(status='unavailable'), dict(incoming_count=1), dict(legs=['a']*5),
                        dict(pdf=True), dict(widths=1), dict(weight='unrecognized'),
                        dict(radiation='massive subtraction'), dict(radiation='inclusive final pair'),
                        dict(radiation='gluon jets'), dict(inclusive_qcd=True), dict(map_cut=True),
                        dict(angular_map='poles'), dict(abs_cos_max=1.), dict(abs_cos_max=0.),
                        dict(energy_GeV=math.inf), dict(masses=[0, 0, 3, 7]),
                        dict(masses=[2, 9, 0, 0]), dict(masses=[0, 0, -1, 0]),
                        dict(masses=[0, 0, math.nan, 0]), dict(masses=[0, 0, 0])):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                angular.validate(inputs(**changes))
        for changes in (dict(order=1), dict(order=2.5), dict(order=8, max_order=15),
                        dict(rtol=0.), dict(rtol=-1.), dict(rtol=math.nan),
                        dict(atol_pb=math.inf), dict(atol_pb=-1.)):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                angular.validate(inputs(), **changes)

    @unittest.skipUnless(shutil.which('c++'), 'The host callback requires C++17')
    def test_massive_flux_average_and_identical_daughters(self):
        # Compile the real exported callback with a polynomial in place of
        # amp2. Its physical order changes the incident average by 1/4.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'inputs.hpp').write_text("""
#define HC_HEADER "neutral_boson.hpp"
#define HC_NEUTRAL_BOSON
#define HC_FINITE_ORDER
constexpr int hc_cosine_sign=-1, hc_symmetry=2;
constexpr long double hc_beam_ratio=.25L;
constexpr char hc_models[]="", hc_key[]="test";
constexpr double hc_parameters[6]{}, hc_fermions[1]{}, hc_m[]={2.,3.,4.,4.};
constexpr double hc_energy=10., hc_cut=.6;
""")
            (root/'model.hpp').write_text("""
#include <array>
#include <stdexcept>
namespace hepcat { struct model { model(const char*,int,const char*,int) {} }; }
""")
            (root/'sm_ew.hpp').write_text("""
namespace hepcat::sm_loop {
struct inputs { double mz,mw,mh,alpha,scale; std::array<double,1> masses; };
inputs model_ew_inputs(const model&) { return {}; }
double model_alpha_s(const model&) { return 0; }
}
""")
            (root/'neutral_boson.hpp').write_text("""
namespace neutral_boson_project {
struct process {
    long double z;
    process(const hepcat::model&,const char*,long double,long double x):z(x) {}
    long double amp2() const { return 3+z+z*z; }
};
}
""")
            lib = root/'event.so'
            subprocess.run(['c++', '-std=c++17', '-fPIC', '-shared', '-I', tmp,
                            HOSTS/'particle/provider.cpp', '-o', lib], check=True)
            data = inputs(legs=['a', 'b', 'c', 'c'], masses=[2., 3., 4., 4.], abs_cos_max=.6)
            result = angular.integrate(lib, data)
        pin, pout = math.sqrt(75.*99.)/20., 3.
        expected = 389379338*pout/(32*math.pi*100*pin) * 1.2*(3+.6**2/3)/8
        self.assertTrue(result['converged'])
        self.assertAlmostEqual(result['value_pb']/expected, 1., places=13)


if __name__ == '__main__':
    unittest.main()
