// Pointwise tests of the numerical gluon fusion interfaces.
// Run scatter.py first. See Documentation/Source/SM-loop-hosts.md.
#include "external-model.hpp"
#include "calchep-spinas-runtime.hpp"
#include <cmath>
#include <cstdio>
#include <stdexcept>

using Process = native_export::Process;
#include "calchep-model.inc"
extern "C" {
#include "madevent.c"
}

const double initial_energy = hc_roots / 2.;
const double m3 = hc_m3, m4 = hc_m4;
const double phase = std::sqrt((1.-std::pow((m3+m4)/hc_roots,2)) *
                               (1.-std::pow((m3-m4)/hc_roots,2)));

std::array<double, 16> momenta_at(double x) {
    const double e = initial_energy;
    const double k = e*phase;
    const double px = k*std::sqrt(1.-x*x);
    const double e4 = std::hypot(k,m4);
    return {e,0.,0.,e, e,0.,0.,-e, 2*e-e4,px,0.,k*x, e4,-px,0.,-k*x};
}

// Integrate the spin and color average directly by the two-body formula.
// Include both the momentum ratio and the identical-particle factor.
double quadrature(unsigned n) {
    const double pi = std::acos(-1.);
    double total = 0.;
    for (unsigned j = 0; j<n; ++j) {
        double x = std::cos(pi*(j+.75)/(n+.5)), derivative = 0.;
        for (unsigned iter=0; iter<16; ++iter) {
            double u=1., v=x;
            for (unsigned k=2; k<=n; ++k) {
                const double t=((2*k-1)*x*v-(k-1)*u)/k;
                u=v;
                v=t;
            }
            derivative=n*(x*v-u)/(x*x-1.);
            x-=v/derivative;
        }
        const double w = 2.*hc_cut/((1.-x*x)*derivative*derivative);
        const auto p = momenta_at(hc_cut*x);
        total+=w*averaged_amplitude(p.data());
    }
    return total*389379365.6*phase/((hc_identical ? 64 : 32)*pi*hc_roots*hc_roots);
}

int main() {
    try {
        using Host = hepcat_calchep::NumericalProcess<Process>;
        auto cfg = numerical_configuration();
        cfg.color_summed_integration = false;
        try {
            Host invalid(cfg);
            throw std::runtime_error("Color-summed integration must be opt-in");
        } catch (const std::invalid_argument&) {}
        Host host(numerical_configuration());
        auto ch = host.process_interface();
        if (ch.nin != 2 || ch.nout != 2)
            throw std::runtime_error("Unexpected number of external legs");
        std::puts("cos_theta\taveraged\texpected_weight\tn_calchep\tMadEvent");
        // Include an angle outside the default angular acceptance.
        for (double x : {.6, -.6, .2, .9}) {
            const auto p = momenta_at(x);
            const double averaged = averaged_amplitude(p.data());
            const double ref = std::abs(x)<hc_cut ? averaged/(hc_identical ? 2. : 1.) : 0.;
            double me = -1;
            hc_weight_(p.data(),&me);
            REAL event[16];
            std::copy(p.begin(),p.end(),event);
            int error = 0;
            const double vegas = ch.sqme(1,1.,event,nullptr,&error);
            std::printf("%.1f\t%.16g\t%.16g\t%.16g\t%.16g\n",x,averaged,ref,vegas,me);
            if (error || !(averaged>0.) || !std::isfinite(averaged) ||
                !(std::abs(vegas-ref)<=1e-12*ref && std::abs(me-ref)<=1e-12*ref))
                throw std::runtime_error("Pointwise mismatch");
        }
        const auto a = quadrature(16), b = quadrature(32);
        std::printf("16-node and 32-node cross sections in pb at %.8g GeV: %.14g %.14g\n", hc_roots, a, b);
        if (!(b>0.) || !std::isfinite(b) || !(std::abs(a-b)<1.e-6*b))
            throw std::runtime_error("Angular quadrature did not converge");
    } catch (const std::exception& e) {
        std::fprintf(stderr,"%s\n",e.what());
        return 1;
    }
}
