"""Compile the integration callback against both generations of gluon fusion exports.

The dummy projections test constructor selection and angular conventions only.
The physical comparisons use the generated SPINAS projects and MadLoop.
"""
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


PROVIDER = Path(__file__).resolve().parents[2]/"csource/sm_loop_hosts/particle/provider.cpp"


@unittest.skipUnless(shutil.which("c++"), "The host interface requires a C++17 compiler")
class GluonFusionProvider(unittest.TestCase):
    def test_direct_and_prepared_exports(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"inputs.hpp").write_text("""
#define HC_HEADER "gluon_fusion.hpp"
#define HC_GLUON_FUSION
constexpr char hc_models[]="", hc_key[]="test";
constexpr double hc_parameters[6]{}, hc_fermions[1]{}, hc_m[4]{};
constexpr double hc_energy=10., hc_cut=.8;
constexpr int hc_symmetry=1;
""")
            (root/"model.hpp").write_text("""
#include <array>
#include <stdexcept>
namespace hepcat {
struct model { model(const char*,int,const char*,int) {} };
}
""")
            (root/"sm_ew.hpp").write_text("""
namespace hepcat::sm_loop {
struct inputs { double mz,mw,mh,alpha,scale; std::array<double,1> masses; };
inputs model_ew_inputs(const model&) { return {}; }
double model_alpha_s(const model&) { return 0; }
}
""")
            (root/"gluon_fusion.hpp").write_text("""
namespace gluon_fusion_project {
inline int preparations=0;
#ifdef PREPARED
struct channel { channel(const hepcat::model&,const char*) { ++preparations; } };
#endif
struct process {
    long double result;
    process(const hepcat::model&,const char*,long double e,long double z):result(e+z) {}
#ifdef PREPARED
    process(const channel&,long double e,long double z):result(2*e+z) {}
#endif
    long double amp2() const { return result; }
};
}
""")
            (root/"check.cpp").write_text("""
#include "provider.cpp"
int main() {
    const double p[]={5,0,0,5, 5,0,0,-5, 5,4,0,3, 5,-4,0,-3};
    for (int i=0;i<2;++i)
        if (std::abs(hc_event(p)-EXPECTED)>1.e-12) return 1;
    return gluon_fusion_project::preparations!=COUNT;
}
""")
            for flags, value, count in [([], 10.6, 0), (["-DPREPARED"], 20.6, 1),
                                        (["-DPREPARED","-DHC_FUSION_TRANSFER=-1"], 19.4, 1)]:
                with self.subTest(flags=flags):
                    subprocess.run(["c++", "-std=c++17", "-I", str(PROVIDER.parent), "-I", tmp,
                                    *flags, f"-DEXPECTED={value}", f"-DCOUNT={count}",
                                    "check.cpp", "-o", "check"], cwd=root, check=True)
                    subprocess.run([str(root/"check")], cwd=root, check=True)

            # A timelike-only export must never be used for a spacelike crossing.
            result = subprocess.run(["c++", "-std=c++17", "-I", tmp, "-fsyntax-only",
                                     "-DHC_FUSION_TRANSFER=-1", str(PROVIDER)],
                                    cwd=root, text=True, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Re-export the gluon fusion project", result.stderr)
