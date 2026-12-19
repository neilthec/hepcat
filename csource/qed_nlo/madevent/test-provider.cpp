// Test-only provider. The angular term integrates to zero by reflection.
// It makes the subtracted real weight change sign and the finite virtual
// integral negative. The optional photon test checks a resolved-energy
// threshold and the sector in which the last photon is the softest.
#include <cmath>
#include <string>

namespace {
double mass, energy;
std::string legs;
}

extern "C" int hepcat_nlo_init(const char*, const char* channel, double m,
                                double roots, double, double, double) {
    legs = channel;
    mass = m;
    energy = roots;
    return 0;
}

extern "C" const char* hepcat_nlo_error() { return "Unexpected host kinematics"; }

extern "C" double hepcat_nlo_weight(int mode, const double* p) {
    double balance[4]{};
    const auto count = legs.size() + (mode == 2);
    for (std::size_t j = 0; j < count; ++j) {
        const double* k = p + 4*j;
        double s = 0;
        for (int i = 0; i < 4; ++i) {
            balance[i] += (j < 2 ? 1 : -1)*k[i];
            s += (i ? -1 : 1)*k[i]*k[i];
        }
        if (j < legs.size() && legs[j] != 'a') s -= mass*mass;
        if (std::abs(s) > 1.e-7*energy*energy || k[0] <= 0) return NAN;
    }
    for (double x : balance) if (std::abs(x) > 1.e-7*energy) return NAN;
    if (std::abs(p[0] + p[4] - energy) > 1.e-7*energy) return NAN;
#ifdef HEPCAT_TEST_PHOTON_CUTS
    // Test the two effects separately. By symmetry, tagging one photon
    // as the least energetic keeps the fraction 1/(k+1) for k+1 photons.
    for (std::size_t i = 2; i < legs.size(); ++i) {
        if (legs[i] != 'a') return NAN;
        if (p[4*i] < (mode == 2 ? p[4*(count-1)] : .1*energy)) return 0.;
    }
#endif
    const double z = p[11] / p[8];
    if (mode == 2) return 1. + 3.*z;
    return (mode == 5 ? -1. : 1.) * (1. + .05*z);
}
