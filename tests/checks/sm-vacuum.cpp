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

struct pair_cut { real t,l; };

// Cut both fermions in their center-of-mass frame. Choose the first
// momentum along +z and multiply the two spin columns for each probe.
// H and h are sqrt(E+k) and sqrt(E-k) for each leg. Opposite ends
// interfere with a relative minus for the temporal component.
pair_cut open_pair(real t, real m, real n, real left, real right, real unit) {
    const real plus=(m+n)*(m+n), minus=(m-n)*(m-n);
    if (t<=plus) return {};
    const real phase=std::sqrt((t-plus)/t)*std::sqrt((t-minus)/t);
    const real root=std::sqrt(t), k=phase*root/2;
    const real H=std::sqrt(std::hypot(m,k)+k), h=m/H;
    const real K=std::sqrt(std::hypot(n,k)+k), a=n/K;
    auto sq=[](real x){return x*x;};
    const real time=sq(left*H*a-right*h*K)+sq(left*h*K-right*H*a);
    const real z=sq(left*H*a+right*h*K)+sq(left*h*K+right*H*a);
    const real x=sq(left*H*K+right*h*a)+sq(left*h*a+right*H*K);
    return {unit*phase*(2*x+z)/3, unit*phase*time};
}

// Dispersion for L and C=(T+L)/s, with a subtraction at s=0. The
// variable t=threshold/(1-u^2) removes the square-root endpoint.
// Both spectral functions are constructed from the open spin sums.
pair_cut weak_dispersion(real s, real m, real n, real left, real right, real unit) {
    const real threshold=(m+n)*(m+n);
    constexpr int count=1024;
    real coefficient=0, longitudinal=0;
    for (int i=0;i<=count;++i) {
        const real u=real(i)/count;
        const real weight=(i==0 || i==count ? 1 : i%2 ? 4 : 2)/(3.L*count);
        const real factor=weight*2*s*u/(threshold-s*(1-u*u));
        if (i==count) {
            coefficient+=factor*unit*(2.L/3)*(left*left+right*right);
            longitudinal+=factor*unit*((left*left+right*right)*(m*m+n*n)-4*left*right*m*n);
            continue;
        }
        const real t=threshold/(1-u*u);
        const auto cut=open_pair(t,m,n,left,right,unit);
        coefficient+=factor*(cut.t+cut.l)/t;
        longitudinal+=factor*cut.l;
    }
    return {coefficient,longitudinal};
}

void weak_tests(const hepcat::model& model, sm::vacuum_parameters input) {
    const real cw=input.mw/input.mz, sw=std::sqrt(1-cw*cw);
    struct doublet {const char* down; const char* up; real m,n; int colors;};
    const doublet pairs[]={{"e","ne",.0005L,0,1},{"m","nm",.105L,0,1},{"l","nl",1.777L,0,1},
                           {"d","u",.0047L,.00216L,3},{"s","c",.095L,1.3L,3},{"b","t",4.2L,173,3}};
    real cut=0,subtraction=0,dispersion_error=0;
    unsigned points=0;
    for (const auto& f:pairs) for (int channel:{0,1,2}) {
        const bool w=channel==2;
        const real m=channel==1 ? f.n : f.m, n=w ? f.n : m;
        const real threshold=(m+n)*(m+n);
        const real scale=threshold==0 ? input.mz*input.mz : threshold;
        const real isospin=channel==0 ? -.5L : .5L;
        const real charge=isospin+(f.colors==3 ? 1.L/6 : -.5L);
        const real left=w ? 1/(std::sqrt(2.L)*sw) : (isospin-charge*sw*sw)/(sw*cw);
        const real right=w ? 0 : -charge*sw/cw;
        const real unit=input.alpha*f.colors/(4*pi);
        auto at=[&](real s) {
            if (w) return sm::fermion_ww(model,f.down,f.up,m,n,s,input);
            return sm::fermion_zz(model,channel==0 ? f.down : f.up,m,s,input);
        };
        auto zero=at(0);
        // Compare C at two different nonzero momenta. The unknown
        // subtraction constant C(0) cancels exactly between them.
        const auto below=at(-scale);
        const auto coeff_below=-(below.transverse.finite+below.longitudinal.finite)/scale;
        for (real r:{-1.L,0.L,.5L,1.L,1.25L,5.L}) {
            const real s=r*scale;
            const auto result=at(s);
            const auto& T=result.transverse;
            const auto& L=result.longitudinal;
            const real pole_L=unit*((left*left+right*right)*(m*m+n*n)-4*left*right*m*n);
            const real pole_T=s*unit*(2.L/3)*(left*left+right*right)-pole_L;
            error("Weak L pole",L.pole/scale,pole_L/scale);
            error("Weak T pole",T.pole/scale,pole_T/scale);
            const auto pair=open_pair(s,m,n,left,right,unit);
            cut=std::max({cut,error("Transverse pair cut",T.spectral/scale,pair.t/scale),
                          error("Longitudinal pair cut",L.spectral/scale,pair.l/scale)});
            subtraction=std::max({subtraction,
                error("Transverse subtraction",T.zero_subtracted/scale,
                      (T.finite-zero.transverse.finite)/scale),
                error("Longitudinal subtraction",L.zero_subtracted/scale,
                      (L.finite-zero.longitudinal.finite)/scale)});
            if (r==.5L && threshold>0) {
                const auto a=weak_dispersion(s,m,n,left,right,unit);
                const auto b=weak_dispersion(-scale,m,n,left,right,unit);
                dispersion_error=std::max({dispersion_error,
                    error("Weak C dispersion",(T.finite+L.finite)/s-coeff_below,a.t-b.t),
                    error("Weak L dispersion",L.zero_subtracted/scale,a.l/scale),
                    error("Weak spacelike L",below.longitudinal.zero_subtracted/scale,b.l/scale)});
            }
            if (!threshold && s!=0) {
                const real pole=unit*2*left*left/3;
                error("Neutrino finite",T.finite/s,
                      pole*value(std::log(scale/std::abs(s))+5.L/3,s>0?pi:0));
                error("Neutrino longitudinal",L.finite,0);
            }
            ++points;
        }
    }
    bool rejected=false;
    try { sm::fermion_ww(model,"d","t",.0047L,173,100,input); }
    catch (const std::invalid_argument&) { rejected=true; }
    if (!rejected) throw std::runtime_error("Undeclared charged current accepted");
    auto top=sm::fermion_zz(model,"t",173,input.mz*input.mz,input);
    auto bottom_top=sm::fermion_ww(model,"b","t",4.2L,173,input.mw*input.mw,input);
    std::cout << "Weak finite parts (T,L), GeV^2 at the boson masses\n"
              << "  ZZ top  " << top.transverse.finite << " " << top.longitudinal.finite
              << "\n  WW b t  " << bottom_top.transverse.finite << " " << bottom_top.longitudinal.finite
              << "\nWeak cuts and subtractions at " << points << " flavor-invariant pairs\n"
              << "  Cut / scale squared           " << cut
              << "\n  Subtractions / scale squared  " << subtraction
              << "\n  Dispersion (C, L/threshold)   " << dispersion_error << '\n';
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
    weak_tests(model,in);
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
