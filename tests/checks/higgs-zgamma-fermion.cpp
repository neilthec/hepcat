// Signed h -> Z gamma fermion triangles. The reference functions enter only
// this test. Production integrates the numerator from the charged cycles.
#include "higgs_triangle.hpp"
#include "higgs_zgamma_fermion.hpp"
#include "higgs_zgamma_moments.hpp"
#include "model.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using real = long double;
using value = std::complex<real>;
namespace sm = hepcat::sm_loop;

// A. Djouadi, hep-ph/0503172, Eqs. (2.53) to (2.56). tau=4mf^2/mh^2.
// Use acosh above threshold to avoid cancellation in 1-sqrt(1-tau).
value reference(real mh, real mz, real mf) {
    auto fg = [](real t) -> std::pair<value,value> {
        if (t>=1) {
            const real a = std::asin(1/std::sqrt(t));
            return {a*a,std::sqrt(t-1)*a};
        }
        const value l(std::acosh(1/std::sqrt(t)),-std::acos(-1.L)/2);
        return {-l*l,std::sqrt(1-t)*l};
    };
    const real t=2*mf/mh, l=2*mf/mz, tau=t*t, lambda=l*l;
    const auto [ft,gt] = fg(tau);
    const auto [fl,gl] = fg(lambda);
    const real a = tau*lambda/(tau-lambda);
    const value i1 = a/2 + a*a*((ft-fl)/2.L + (gt-gl)/lambda);
    const value i2 = -a*(ft-fl)/2.L;
    return 4.L*(i1-i2);
}

real compare(const std::string& name, value actual, value expected, real tol=5e-11L) {
    const real e = std::abs(actual-expected);
    if (!(e<=tol)) {
        std::cerr << name << " found " << actual << " expected " << expected
                  << " absolute difference " << e << '\n';
        throw std::runtime_error("Z gamma test failed");
    }
    return e;
}

void run(const hepcat::model& model) {
    constexpr real mh=125, mz=91.1876L, mw=80.4L;
    const real c=mw/mz, s=std::sqrt(1-c*c);
    real unweighted=0, weighted=0, axial=0, uv=0, ward=0, helicity=0;
    value total{};
    int count=0;
    auto test = [&](const char* name, real mf, real charge, real isospin, int colors, bool report) {
        const auto f = sm::higgs_zgamma_fermion(model,name,mh,mz,mw,mf);
        const auto unit = reference(mh,mz,mf);
        const real vector = (isospin-2*charge*s*s)/(2*s*c);
        const value expected = unit*(charge*colors*vector);
        compare("Unit charge",f.charge,charge);
        compare("Color",f.colors,colors,0);
        compare("Scalar normalization",f.yukawa_over_sm,1);
        compare("Vector coupling",f.vector_charge,vector);
        compare("Axial coupling",f.axial_charge,isospin/(2*s*c));
        unweighted=std::max(unweighted,compare("Unit form factor",f.form_factor,unit,
                                            5e-11L*std::min(std::abs(unit),1.L)));
        weighted=std::max(weighted,compare("Weighted form factor",f.weighted,expected,
                                            5e-11L*std::min(std::abs(expected),1.L)));
        axial=std::max(axial,compare("Axial orientations",f.axial_residual,0));
        uv=std::max(uv,compare("UV pole",f.uv_pole,0));
        ward=std::max({ward,compare("Photon Ward",f.ward_photon,0),
                        compare("Z vector current",f.ward_vector,0)});
        helicity=std::max({helicity,compare("Opposite helicities",f.opposite,0),
                           compare("Longitudinal Z",f.longitudinal,0),
                           compare("Equal helicities",f.minus_minus,f.form_factor)});
        if (report) {
            total += f.weighted;
            std::cout << name << "  " << mf << "  " << f.weighted << '\n';
        }
        ++count;
    };
    std::cout << std::setprecision(14)
              << "h -> Z gamma, charged fermions only. h=125, Z=91.1876, W=80.4 GeV.\n"
              << "Species   m (GeV)   weighted contribution (real, imaginary)\n";
    test("t",173,2.L/3,.5L,3,true);
    test("b",4.2L,-1.L/3,-.5L,3,true);
    test("c",1.3L,2.L/3,.5L,3,true);
    test("s",.095L,-1.L/3,-.5L,3,true);
    test("u",.00216L,2.L/3,.5L,3,true);
    test("d",.0047L,-1.L/3,-.5L,3,true);
    test("e",.0005L,-1,-.5L,1,true);
    test("m",.105L,-1,-.5L,1,true);
    test("l",1.777L,-1,-.5L,1,true);
    for (real mass:{40.L,mz/2,50.L,mh/2,70.L,100.L})
        test("t",mass,2.L/3,.5L,3,false);
    std::cout << "Sum  " << total << "\nMaximum absolute residuals for " << count << " tests\n"
              << "  Unit form factor       " << unweighted
              << "\n  Weighted form factor   " << weighted
              << "\n  Axial cancellation     " << axial
              << "\n  Ultraviolet pole       " << uv
              << "\n  Ward and current       " << ward
              << "\n  Helicity               " << helicity << '\n';
    // For a massless second vector the moments must agree with the
    // separately integrated photon triangle, including both cut branches.
    for (real a:{.01L,3.2L,4.L,5.L,10.L}) {
        const auto m = sm::integrate_zgamma(a,0,96);
        const auto g = sm::integrate_triangle(a,96);
        compare("Massless one",m.one,g.one);
        compare("Massless xy",m.xy,g.xy);
        compare("Massless yz",m.yz,g.x-g.xx-g.xy);
        compare("Massless x",m.x,g.x);
        compare("Massless xx",m.xx,g.xx);
        compare("Massless y",m.y,g.x);
        compare("Massless yy",m.yy,g.xx);
    }
    // The direct difference of two reference functions in this soft region
    // loses about twenty decimal places. These two values were evaluated
    // with the same published functions at 70 decimal digits (m_h=125,
    // m_Z=124.99999999, in GeV), on opposite sides of the pair threshold.
    auto soft = [&](real mf) {
        return sm::higgs_zgamma_fermion(model,"t",125,124.99999999L,mw,mf).form_factor;
    };
    compare("Soft below threshold",soft(173),-1.44940525289197674949L);
    compare("Soft above threshold",soft(45),
            value(.42852162190355807027L,-1.73849161419491450501L));
    bool rejected = false;
    try { sm::higgs_zgamma_fermion(model,"t",mz,mz,mw,173); }
    catch (const std::invalid_argument&) { rejected=true; }
    if (!rejected) throw std::runtime_error("Zero photon energy should have been rejected");
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc!=2) throw std::runtime_error("Supply the HEPCAT models directory");
        run(hepcat::model(argv[1],1,"SM"));
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
