// Verification only. Feynman-gauge (xi=1) W, Goldstone and ghost triangles
// and the charged-fermion Passarino-Veltman reduction. No HEPCAT loop
// integrals, tree blocks, form factors or fitted coefficients in the reference.
//
// D. T. Tran et al., arXiv:2103.14248, Fig. A.1 and Table A.3.
// K. H. Phan and D. T. Tran, arXiv:2103.10045, Eq. (35) and Table 1.
// L. T. Hue et al., arXiv:1712.05234, Eqs. (15),(19) and Appendix A.
#include "higgs_top.hpp"
#include "higgs_vector.hpp"
#include "higgs_zgamma_fermion.hpp"
#include "model.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
using real = long double;
using value = std::complex<real>;
namespace sm = hepcat::sm_loop;

struct triangle {
    value constant{}, x{}, y{}, xy{};
};

// Three denominators have routings l, l-Z, l-Z-photon, and weights
// y, 1-x-y, x. With x=(1-y)u, integrate 1 and u over A-Bu exactly.
// Integrate the other parameter along y(w)=w+i*w(1-w)(1-2w). The
// imaginary part of y(1-y) is nonnegative, giving the -i0 prescription.
// A logistic map resolves the endpoints for light charged particles.
// The grid omits w=1/2. Use nonthreshold masses in this independent check.
triangle contour(real s, real z, int density) {
    triangle t;
    for (int j=-60*density; j<60*density; ++j) {
        const real r=(j+.5L)/density;
        const real w=1/(1+std::exp(-r)), other=1/(1+std::exp(r));
        const real u=w*other, v=other-w;
        const value y(w,u*v), left(other,-u*v);
        const value dy=value(1,v*v-2*u)*(u/density);
        const value a=1.L-z*y*left, b=(s-z)*y*left;
        value f{}, g{};
        if (std::abs(b)<.25L*std::abs(a)) {
            value power=1;
            for (int n=0; std::abs(power)>std::numeric_limits<real>::epsilon(); ++n) {
                f += power/real(n+1);
                g += power/real(n+2);
                power *= b/a;
            }
            f /= a;
            g /= a;
        } else {
            f=(std::log(a)-std::log(1.L-s*y*left))/b;
            g=(a*f-1.L)/b;
        }
        t.constant += dy*left*f;
        t.y += dy*left*f*y;
        t.x += dy*left*left*g;
        t.xy += dy*left*left*g*y;
    }
    return t;
}

// Select the crossed product of the two polarization-momentum
// contractions. Terms proportional to the polarization scalar product
// drop out of this projection, including all bubble diagrams in xi=1.
// Loop momentum pairs tracing to a metric also drop out. What remains
// can be evaluated at the shifted loop momentum (1-y)Z+x*photon.
struct gauge_classes {
    value a,c,e,h,j;
    value total() const { return a+c+e+h+j; }
};

gauge_classes feynman_gauge(const triangle& p, real s, real z) {
    // Divide out cot(theta_W) for Z gamma. In these units the neutral
    // W-Goldstone coupling is proportional to z-1 and the neutral
    // Goldstone pair to (2-z)/2, also for two photons at z=0.
    const auto [one,x,y,xy] = p;
    const real t=z-1;
    // (a) The two cubic spin-one vertices give 4+x+y-10xy per order.
    // (c,e) Distinguish which boson emits at the mixed W-Goldstone
    // interaction. Swapping x and y is essential with a massive Z.
    // (h,j) The charged scalar and ghost loops have opposite statistics.
    return {
        2.L*(4.L*one+x+y-10.L*xy),
        (4.L*one-2.L*y-4.L*x-xy)-t*(4.L*one-2.L*x-4.L*y-xy),
        2*t*(xy-2.L*y)-(1-t)*(xy-2.L*x),
        -2*s*(1-t)*xy,
        2.L*xy
    };
}

value fermion(const triangle& p) {
    // Equal-mass, diagonal scalar coupling. With m^2 absorbed into
    // C_ij(z,0,s), C_0 = -int 1/D and C_2 = int x/D. The axial terms
    // cancel between conjugate orientations in the reference reduction.
    const value c0=-p.constant, c2=p.x, c22_plus_c12=p.xy-p.x;
    return 4.L*(c0+4.L*(c22_plus_c12+c2));
}

real check(const std::string& label, value actual, value expected, real tolerance=2e-10L) {
    const real e=std::abs(actual-expected);
    if (!(e<=tolerance)) {
        std::cerr << std::setprecision(15) << label << " found " << actual << " expected "
                  << expected << " absolute discrepancy " << e << '\n';
        throw std::runtime_error("Higgs Feynman check failed");
    }
    return e;
}

void compare_tables() {
    // Nonzero diagram classes in the xi=1 columns of Table 1 in
    // arXiv:2103.10045 and arXiv:2103.14248, respectively. The first
    // quotes A21 with the opposite sign. The second strips e*g^2/(16*pi^2)
    // and has units of inverse GeV. Convert each class separately.
    constexpr real mh=125, mw=80.4L, mz=91.2L;
    const real s=(mh/mw)*(mh/mw), z=(mz/mw)*(mz/mw);
    const auto aa=feynman_gauge(contour(s,0,40),s,0);
    const auto za=feynman_gauge(contour(s,z,40),s,z);
    check("aa (a)",-aa.a,-4.882018101498933L);
    check("aa (c)",-aa.c,-2.345059943153266L);
    check("aa (e)",-aa.e,-1.591326628583693L);
    check("aa (h)",-aa.h,.6243029825430905L);
    check("aa (j)",-aa.j,-.12913901976434381L);
    check("za (a)",za.a/mz,.06215891398415416L);
    check("za (c)",za.c/mz,.011041675936102476L);
    check("za (e)",za.e/mz,.0004225556213988878L);
    check("za (h)",za.h/mz,-.002769766130017844L);
    check("za (j)",za.j/mz,.001606436079367905L);
}

void run(const hepcat::model& model) {
    compare_tables();
    constexpr real mw=80.4L, mz=91.1876L;
    const real cw=mw/mz, sw=std::sqrt(1-cw*cw);
    struct flavor { const char* name; real m,q,t3; int colors; };
    const flavor inputs[] = {
        {"t",173,2.L/3,.5L,3},{"b",4.2L,-1.L/3,-.5L,3},
        {"c",1.3L,2.L/3,.5L,3},{"s",.095L,-1.L/3,-.5L,3},
        {"u",.00216L,2.L/3,.5L,3},{"d",.00470L,-1.L/3,-.5L,3},
        {"l",1.777L,-1,-.5L,1},{"m",.105L,-1,-.5L,1},{"e",.0005L,-1,-.5L,1}
    };
    real integration=0, aa_f=0, aa_w=0, gg=0, za_f=0, za_w=0;
    auto moments = [&](real s, real z) {
        const auto p=contour(s,z,40), r=contour(s,z,20);
        integration=std::max({integration,check("Contour constant",p.constant,r.constant),
                              check("Contour x",p.x,r.x),check("Contour y",p.y,r.y),
                              check("Contour xy",p.xy,r.xy)});
        return p;
    };
    std::cout << std::setprecision(14)
              << "Higgs amplitudes versus independent Feynman parameter integration\n"
              << "W classes (a,c,e,h,j) agree separately with both published tables.\n"
              << "mh (GeV)    reference aa    reference gg    reference Z gamma\n";
    for (real mh : {125.L,200.L,400.L,700.L}) {
        const real s=(mh/mw)*(mh/mw), z=(mz/mw)*(mz/mw);
        value aa=feynman_gauge(moments(s,0),s,0).total();
        value za=(cw/sw)*feynman_gauge(moments(s,z),s,z).total();
        value gluons{};
        aa_w=std::max(aa_w,check("aa W",sm::higgs_vector(model,mh,mw,96).weighted,aa));
        za_w=std::max(za_w,check("Z gamma W",sm::higgs_zgamma_vector(model,mh,mz,mw,96).weighted,za));
        for (const auto& f : inputs) {
            const real a=(mh/f.m)*(mh/f.m), b=(mz/f.m)*(mz/f.m);
            const value unit=fermion(moments(a,0));
            const value photon=(f.colors*f.q*f.q)*unit;
            const value neutral=(f.colors*f.q*(f.t3-2*f.q*sw*sw)/(2*sw*cw))*fermion(moments(a,b));
            aa_f=std::max(aa_f,check("aa fermion",sm::higgs_fermion(model,f.name,mh,f.m,96).weighted,photon));
            za_f=std::max(za_f,check("Z gamma fermion",sm::higgs_zgamma_fermion(model,f.name,mh,mz,mw,f.m,96).weighted,neutral));
            aa += photon;
            za += neutral;
            if (f.colors==3) {
                // Tr(T^a T^b) = delta^{ab}/2, per diagonal color.
                gg=std::max(gg,check("gg fermion",sm::higgs_fermion(model,f.name,mh,f.m,96,true).weighted,unit/2.L));
                gluons += unit/2.L;
            }
        }
        std::cout << mh << "   " << aa << "   " << gluons << "   " << za << '\n';
    }
    std::cout << "Maximum absolute differences for signed complex form factors\n"
              << "  aa fermions   " << aa_f << "\n  aa W          " << aa_w
              << "\n  gg quarks     " << gg << "\n  Z gamma fermions " << za_f
              << "\n  Z gamma W     " << za_w
              << "\n  Contour refinement (moments) " << integration << '\n';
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
