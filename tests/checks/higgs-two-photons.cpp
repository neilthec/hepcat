// Independent checks of h -> gamma gamma. Run with the models directory.
// For an optional external check compile with -DHEPCAT_TEST_SLHAPLUS on
// GCC/Clang and link CalcHEP's lib/libSLHAplus.a and lib/ntools.a.
#include "higgs_top.hpp"
#include "higgs_vector.hpp"
#include "model.hpp"
#include "sewing_model.hpp"
#include "validation_numeric.hpp"
#include "chart_scalar.hpp"

#include <array>
#include <vector>

#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

#ifdef HEPCAT_TEST_SLHAPLUS
extern "C" {
    __complex__ double HggF(double);
    __complex__ double HggV(double);
}
#endif

namespace {
using real = long double;
using complex = std::complex<real>;
constexpr real pi = 3.141592653589793238462643383279502884L;
enum class loop { top, w };

// Marciano, Zhang and Willenbrock, arXiv:1109.5304, Eqs. (2)-(6).
// z = mh^2/(4m^2). Strip Nc Q^2 from the fermion contribution.
complex published(loop particle, real z) {
    const real beta = 1/z;
    const complex a = z <= 1 ? complex(std::asin(std::sqrt(z)), 0)
                             : complex(pi/2, std::acosh(std::sqrt(z)));
    if (particle == loop::top) return -2*beta*(1.L + (1-beta)*a*a);
    return 2 + 3*beta + 3*beta*(2-beta)*a*a;
}

// Unsubtracted four-dimensional dispersion integral. This computes no
// additive constant. See Melnikov and Vainshtein, arXiv:1601.00406, Eq. (4).
// For v = sqrt(1 - 4m^2/s'), the measure times Im F(s')/pi becomes
// g(v) dv/(1-z+z v^2-i0). Set v = tanh(x) to remove the endpoint log.
complex dispersive(loop particle, real z) {
    const auto g = [particle](real x, real v) {
        return x*v*(particle == loop::top ? -4*v*v : 6*(1+v*v));
    };
    // For z>1, subtract the numerator at the pole and restore its
    // principal value and absorptive part by analytic integration.
    const real v0 = z > 1 ? std::sqrt((z-1)/z) : 0, x0 = std::atanh(v0);
    const real g0 = g(x0, v0);
    constexpr real dx = 1.L/64;
    real sum = 0;
    for (unsigned j=0; j<24*64; ++j) {
        const real x = (j+.5L)*dx, v = std::tanh(x), c = std::cosh(x);
        const real d = z > 1 ? z*(v-v0)*(v+v0) : (1-z)+z*v*v;
        sum += (g(x,v)-g0)/(d*c*c);
    }
    const complex pole = z > 1 ? g0*complex(-x0,pi/2)/(z*v0) : complex{};
    return sum*dx + pole;
}

real check(const std::string& label, complex value, complex expected, real tolerance) {
    const real error = std::abs(value-expected);
    if (!(error <= tolerance)) {
        std::ostringstream msg;
        msg << std::setprecision(16) << label << " gave " << value
            << ", expected " << expected << ", absolute error " << error;
        throw std::runtime_error(msg.str());
    }
    return error;
}

namespace val = hepcat::validation;
using spins = std::array<std::array<complex,3>,3>;

// Physical cut. Both trees have a charged pair incoming. E and all
// momenta are in units of the cut mass. The scattering plane is xz.
spins cut_tree(const val::expression_evaluator& amplitude, real E, real z,
               loop particle, bool photons) {
    const real k=std::sqrt(E*E-1), x=std::sqrt(1-z*z);
    val::point p;
    p.momenta={{E,k*x,0,k*z},{E,-k*x,0,-k*z}};
    p.masses={1,1};
    if (photons) {
        p.momenta.push_back({-E,0,0,-E});
        p.momenta.push_back({-E,0,0,E});
        p.masses.insert(p.masses.end(),{0,0});
    } else {
        p.momenta.push_back({-2*E,0,0,0});
        p.masses.push_back(2*E);
    }
    for (const auto& a:p.momenta) for (const auto& b:p.momenta)
        p.scalar_products.push_back(a[0]*b[0]-a[1]*b[1]-a[3]*b[3]);

    const auto count = p.masses.size();
    p.angles.resize(count); p.squares.resize(count);
    p.angle_basis.resize(count); p.square_basis.resize(count);
    if (photons) {
        // Cross the photons by negating their angle spinors.
        // This phase convention gives [34]^2=s.
        p.squares[2]={std::sqrt(2*E),0};
        p.squares[3]={0,std::sqrt(2*E)};
        for (int i:{2,3}) {
            p.square_basis[i][1]=p.squares[i];
            for (int a:{0,1}) p.angles[i][a]=-p.squares[i][a];
            p.angle_basis[i][0]=p.angles[i];
        }
    }
    // Evaluate one diagonal entry of the color delta. Sum colors below.
    using hepcat::chart_detail::mix;
    while (mix(p.color_seed^mix(1))%3 != mix(p.color_seed^mix(2))%3) {
        if (++p.color_seed > 256) throw std::runtime_error("No diagonal top color");
    }
    const real big=std::sqrt(E+k), small=1/big;
    const real c=std::sqrt((1+z)/2), s=std::sqrt((1-z)/2);
    for (int i:{0,1}) {
        const real a=i==0?c:s, b=i==0?s:-c;
        p.angle_basis[i]={val::spinor{big*a,big*b},val::spinor{-small*b,small*a}};
        p.square_basis[i]={val::spinor{small*b,-small*a},val::spinor{big*a,big*b}};
    }
    // For spin one, recover the normalized mixed spin from the quadratic
    // polynomial at (1,1), subtracting the two pure states.
    auto state = [&](int i,int j) {
        for (int a:{0,1}) {
            p.angles[i][a]=p.squares[i][a]=0;
            for (int b:{0,1}) if (b==j || j==2) {
                p.angles[i][a]+=p.angle_basis[i][b][a];
                p.squares[i][a]+=p.square_basis[i][b][a];
            }
        }
    };
    spins result{};
    const int n = particle==loop::w ? 3 : 2;
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
        state(0,i); state(1,j);
        result[i][j]=amplitude(p);
    }
    if (n==3) {
        for (auto& row:result) row[2]=(row[2]-row[0]-row[1])/std::sqrt(2.L);
        for (int j=0;j<3;++j)
            result[2][j]=(result[2][j]-result[0][j]-result[1][j])/std::sqrt(2.L);
    }
    return result;
}

// Compute the discontinuity purely from tree inputs. Set e=v_Higgs=m=1.
// In these units the transverse ++ amplitude is s F/(16 pi^2).
complex cut_imaginary(const hepcat::model& sm, const hepcat::sewing_model& sewn,
                      loop particle, real E) {
    const bool top=particle==loop::top;
    const std::string f=top?"t":"W+", antiparticle=top?"T":"W-";
    std::size_t trees=0;
    const auto gg=hepcat::generation::sew_matched_trees(
        sewn.blocks,{f,antiparticle,"A.+","A.+"},trees);
    const auto h=sm.retrieve_amplitude({f,antiparticle,"h"});
    const auto pars=val::model_parameters(sm,{{"Mtp",1},{"EE",1},{"MW",1},{"SW",.5L},{"Mh",2*E}});
    hepcat::Algebra a;
    using hepcat::validation_detail::import_expression;
    const val::expression_evaluator to_photons(a,import_expression(a,gg),pars,
        top ? std::vector<int>{3,-3,1,1} : std::vector<int>{});
    const val::expression_evaluator to_higgs(a,import_expression(a,h),pars);

    // z = cos(theta). Change variables to u = atanh(speed*z) to resolve
    // both forward peaks. The azimuthal integral for equal helicities is 2 pi.
    const real speed=std::sqrt(1-1/(E*E)), end=std::atanh(speed);
    constexpr int n=16;
    const real step=2*end/n;
    complex sum{};
    for (int j=0;j<n;++j) {
        const real u=(j+.5L)*step-end, z=std::tanh(u)/speed;
        const auto L=cut_tree(to_photons,E,z,particle,true);
        const auto R=cut_tree(to_higgs,E,z,particle,false);
        complex product{};
        for (int i=0;i<3;++i) for (int k=0;k<3;++k)
            product+=L[i][k]*std::conj(R[i][k]);
        sum+=step*(1-speed*speed*z*z)*product; // includes speed from phase space
    }
    const real s=4*E*E;
    return (top?3.L:1.L)*pi*sum/(2*s);
}

struct errors {
    real published = 0, dispersion = 0, ward = 0, helicity = 0, uv = 0, cut = 0;
#ifdef HEPCAT_TEST_SLHAPLUS
    real calchep = 0;
#endif
};

constexpr real tolerance = 2e-9L;
template<class Result>
complex compare(loop particle, real z, const Result& result, errors& worst) {
    const bool top = particle == loop::top;
    const std::string name = std::string(top ? "top" : "W") +
                             " at mh/(2m)=" + std::to_string(std::sqrt(z)) + " ";
    const auto f = result.form_factor;
    const complex ref = published(particle,z);
    worst.published = std::max(worst.published, check(name+"form factor",f,ref,tolerance));
    check(name+"weighted", result.weighted, (top ? 4.L/3 : 1.L)*ref,2*tolerance);

    const complex difference = f - dispersive(particle,z);
    worst.dispersion = std::max(worst.dispersion,
        check(name+"sewn minus dispersive",difference,top ? 0.L : 2.L,tolerance));
    worst.ward = std::max({worst.ward,check(name+"Ward 1",result.ward1,0,tolerance),
                                      check(name+"Ward 2",result.ward2,0,tolerance)});
    worst.helicity = std::max({worst.helicity,
        check(name+"opposite helicities",result.opposite,0,tolerance),
        check(name+"equal helicities",result.minus_minus,f,tolerance)});

#ifdef HEPCAT_TEST_SLHAPLUS
    // CalcHEP 3.9.2 uses the opposite overall sign. Its exact z=1
    // special case sets the scalar function to zero, so use the two
    // other independent checks at that isolated kinematic point.
    if (z != 1) {
        const auto ch = top ? HggF(double(z)) : HggV(double(z));
        const complex external(-__real__ ch,-__imag__ ch);
        worst.calchep = std::max(worst.calchep,check(name+"CalcHEP",f,external,tolerance));
    }
#endif
    return difference;
}

void run(const hepcat::model& sm) {
    constexpr real mt=173, mw=80.4L;
    errors top_errors, w_errors;
    const auto sewn=hepcat::make_sewing_model(sm);
    std::cout << std::setprecision(13)
              << "Higgs decay to two photons, top and W contributions only\n"
              << "Masses in GeV. Each form factor is (real, imaginary).\n"
              << "mh   weighted top   W   sum   W minus dispersion\n";
    auto test = [&](real mh, real top_mass, real w_mass, bool report) {
        const auto top = hepcat::sm_loop::higgs_top(sm,mh,top_mass,64);
        const real rt = mh/(2*top_mass);
        compare(loop::top,rt*rt,top,top_errors);
        top_errors.uv = std::max(top_errors.uv,check("top UV pole",top.uv_pole,0,tolerance));
        check("top charge",top.charge,2.L/3,tolerance);
        check("top colors",top.colors,3,0);

        const auto w = hepcat::sm_loop::higgs_vector(sm,mh,w_mass,64);
        const real rw = mh/(2*w_mass);
        const auto delta = compare(loop::w,rw*rw,w,w_errors);
        w_errors.uv = std::max(w_errors.uv,check("W UV pole",w.uv_residual,0,tolerance));

        check("W large-s limit",w.large_s_limit,2,tolerance);
        if (rt>1)
            top_errors.cut = std::max(top_errors.cut,check("top two-tree cut",
                cut_imaginary(sm,sewn,loop::top,rt),top.weighted.imag(),tolerance));
        if (rw>1)
            w_errors.cut = std::max(w_errors.cut,check("W two-tree cut",
                cut_imaginary(sm,sewn,loop::w,rw),w.weighted.imag(),tolerance));

        if (report)
            std::cout << mh << "  " << top.weighted << "  " << w.weighted << "  "
                      << top.weighted+w.weighted << "  " << delta << '\n';
    };
    test(125,mt,mw,true);
    test(800,mt,mw,true);
    // Equal test masses allow the identical threshold scan for both spins.
    for (real r : {.05L,.35L,.70L,.95L,1.L,1.1L,1.75L,4.L})
        test(200*r,100,100,false);

    auto summary = [](const char* label, const errors& worst) {
        std::cout << label << " maximum absolute residuals\n"
                  << "  Published form factor    " << worst.published
                  << "\n  Dispersive difference    " << worst.dispersion
                  << "\n  Two-tree unitarity cut   " << worst.cut
                  << "\n  Photon Ward identities   " << worst.ward
                  << "\n  Photon helicities        " << worst.helicity
                  << "\n  Ultraviolet pole         " << worst.uv << '\n';
#ifdef HEPCAT_TEST_SLHAPLUS
        std::cout << "  CalcHEP SLHAplus         " << worst.calchep << '\n';
#endif
    };
    summary("Top",top_errors);
    summary("W",w_errors);
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("Expected the models directory");
        run(hepcat::model(argv[1],1,"SM"));
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "h -> gamma gamma validation failed. " << e.what() << '\n';
        return 1;
    }
}
