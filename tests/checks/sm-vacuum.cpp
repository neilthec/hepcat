// Signed tests of the charged-fermion vacuum polarization in elementary SM.
#include "sm_vacuum.hpp"
#include "qed_loop.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
namespace sm = hepcat::sm_loop;
namespace qed = hepcat::qed_loop;
using real=long double;
using value=std::complex<real>;
const real pi=std::acos(-1.L);

// Independent two-body discontinuity in units of the UV pole.
real spectral(real s) {
    if (s<=4) return 0;
    const real v=std::sqrt(1-4/s);
    return v*(1+2/s);
}

// Integrate the once-subtracted dispersion relation for this spectral
// density, with t/m^2=4/(1-v^2). After dividing by the pole, the
// integrand is v^2 (3-v^2)/(v^2-r-i0), r=1-4/s. Polynomial division
// leaves a single logarithm or arctangent. The cut at r=0 is integrable.
value dispersion(real s) {
    if (s==0) return {};
    if (s==4) return 8.L/3;
    const real r=1-4/s, b=std::sqrt(std::abs(r));
    value h;
    if (r<0) h=std::atan(1/b)/b;
    else if (r>1) h=-std::atanh(1/b)/b;
    else h=value(-std::atanh(b),pi/2)/b;
    return (8.L/3-r)+r*(3-r)*h;
}

real error(const char* label, value actual, value expected, real tol=5e-12L) {
    const real err=std::abs(actual-expected);
    if (!(err<=tol)) {
        std::cerr << std::setprecision(17) << label << " found " << actual << " expected "
                  << expected << " absolute error " << err << '\n';
        throw std::runtime_error("SM vacuum polarization failure");
    }
    return err;
}

void run(const std::string& models) {
    const hepcat::model model(models,1,"SM",3);
    const sm::vacuum_parameters in{91.1876L,1/137.035999084L,.118L,91.1876L,80.4L};
    const real cw=in.mw/in.mz, sw=std::sqrt(1-cw*cw);
    struct input { const char* name; real m,q,t3; int c; };
    const input flavors[]{
        {"e",.0005L,-1,-.5L,1},{"m",.105L,-1,-.5L,1},{"l",1.777L,-1,-.5L,1},
        {"u",.00216L,2.L/3,.5L,3},{"d",.00470L,-1.L/3,-.5L,3},
        {"s",.095L,-1.L/3,-.5L,3},{"c",1.3L,2.L/3,.5L,3},
        {"b",4.2L,-1.L/3,-.5L,3},{"t",173,2.L/3,.5L,3}
    };
    real disp=0, cut=0, scale=0, pole=0, qed_err=0;
    unsigned points=0;
    for (auto f:flavors) {
        const real vector=(f.t3-2*f.q*sw*sw)/(2*sw*cw);
        for (real s:{-100.L,-2.L,0.L,1.L,3.75L,4.L,4.25L,10.L,100.L}) {
            auto p=sm::fermion_vacuum(model,f.name,f.m,s*(f.m*f.m),in);
            auto test=[&](const sm::vacuum_component& term, real weight) {
                const real expected=weight/(3*pi);
                pole=std::max(pole,error("UV pole",term.pole,expected));
                cut=std::max(cut,error("Cut",term.spectral,expected*spectral(s)));
                disp=std::max(disp,error("Dispersion",term.zero_subtracted,expected*dispersion(s)));
                scale=std::max(scale,error("Finite part",term.finite,expected*
                             (dispersion(s)+2*std::log(in.scale/f.m))));
            };
            test(p.photon,in.alpha*f.c*f.q*f.q);
            test(p.photon_z,in.alpha*f.c*f.q*vector);
            test(p.gluon,f.c==3 ? in.alpha_s/2 : 0);
            ++points;
        }
    }
    // Same electron, different model input and implementation. The QED
    // scheme also requires an IR mass and a heavy subtraction mass. Neither
    // one appears in the dimensionally regulated photon polarization.
    const hepcat::model vertices(models,3,"QED",3), catalog(models,4,"QED",4);
    const real charge=std::sqrt(4*pi*in.alpha);
    const qed::two_point reference(vertices,catalog,{1,charge,.25L,8,in.scale});
    for (real s:{-10.L,-2.L,0.L,1.L,3.75L,4.L,4.25L,10.L}) {
        const auto a=sm::fermion_vacuum(model,"e",1,s,in).photon;
        qed_err=std::max(qed_err,error("QED pair cut",a.spectral,reference.cut(s).Pi));
        for (auto route:{qed::method::sewing,qed::method::dispersion}) {
            const auto d=reference.evaluate(s,route).dimensional;
            qed_err=std::max({qed_err,error("QED UV pole",a.pole,d.pole.Pi),
                              error("QED finite",a.finite,d.finite.Pi),
                              error("QED subtracted",a.zero_subtracted,d.on_shell.Pi)});
        }
    }
    const auto low=sm::fermion_vacuum(model,"t",1,1e-10L,in).photon;
    error("Low-energy slope",low.zero_subtracted/(1e-10L*low.pole),.2L,1e-10L);
    const auto high=sm::fermion_vacuum(model,"t",1,-1e12L,in).photon;
    error("High-energy constant",high.zero_subtracted/high.pole+std::log(1e12L),5.L/3,2e-10L);
    // At sin^2(theta_W)=0.36 the electron vector Z coupling changes
    // sign. A squared electric charge in the mixing entry would fail.
    auto changed=in;
    changed.mw=.8L*in.mz;
    const auto mixed=sm::fermion_vacuum(model,"e",1,8,changed);
    error("Mixing sign",mixed.photon_z.zero_subtracted/mixed.photon.zero_subtracted,
          -(-.5L+2*.36L)/(2*.6L*.8L));
    const auto top=sm::fermion_vacuum(model,"t",173,in.mz*in.mz,in);
    changed=in;
    changed.scale*=2;
    const auto scaled=sm::fermion_vacuum(model,"t",173,in.mz*in.mz,changed);
    error("Scale log",scaled.gluon.finite-top.gluon.finite,std::log(4.L)*top.gluon.pole);
    error("Scale independence",scaled.gluon.zero_subtracted,top.gluon.zero_subtracted);
    bool rejected=false;
    try { sm::fermion_vacuum(model,"e",0,-1,in); }
    catch (const std::invalid_argument&) { rejected=true; }
    if (!rejected) throw std::runtime_error("Massless subtraction at zero accepted");
    std::cout << std::setprecision(14)
              << "Top, m=173 GeV at p^2=mZ^2, zero-subtracted transverse coefficients\n"
              << "  photon   " << top.photon.zero_subtracted
              << "\n  photon-Z " << top.photon_z.zero_subtracted
              << "\n  gluon    " << top.gluon.zero_subtracted
              << "\nMaximum absolute residuals at " << points << " species-invariant pairs\n"
              << "  UV poles    " << pole << "\n  cuts        " << cut
              << "\n  dispersion  " << disp << "\n  finite part " << scale
              << "\n  QED two-point comparison at eight invariants  " << qed_err << '\n';
}
} // namespace

int main(int argc,char** argv) {
    try {
        if (argc!=2) throw std::runtime_error("Supply the HEPCAT models directory");
        run(argv[1]);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
