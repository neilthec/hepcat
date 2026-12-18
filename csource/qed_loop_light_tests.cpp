// Signed pure-photon tests with all momenta incoming. The loop is massive
// and all test points are below threshold. No saved numerical data is read.
#include "qed_loop_amplitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace hepcat::qed_loop;
using photons = std::vector<external>;
constexpr real pi = 3.141592653589793238462643383279502884L;
constexpr real charge = .37L;
constexpr value I(0,1);

void near(value actual, value expected, real tolerance, const std::string& label) {
    if (std::abs(actual-expected) <= tolerance) return;
    std::ostringstream error;
    error << std::setprecision(17) << label << " expected " << expected
          << ", got " << actual << ", tolerance " << tolerance;
    throw std::runtime_error(error.str());
}

// Invert the two-spinor map on z |a>[b|. Use a transpose, without
// complex conjugation, because crossing changes just the angle spinor.
momentum dyad(const spinor& a, const spinor& b, value z) {
    z /= 2;
    return {z*(a[0]*b[0]+a[1]*b[1]), z*(a[0]*b[1]+a[1]*b[0]),
            I*z*(a[0]*b[1]-a[1]*b[0]), z*(a[0]*b[0]-a[1]*b[1])};
}

value det(const spinor& a, const spinor& b) {
    return a[0]*b[1]-a[1]*b[0];
}

// sqrt(s)=m=1 and cos(theta)=3/5. Angle brackets are determinants,
// square brackets their negatives. The all-plus phase [12][34]/<12><34> is 1.
photons scattering(const std::string& helicities, unsigned reference=1) {
    const real r = 1/std::sqrt(5.L);
    const std::array<spinor,4> square = {{{1,0},{0,1},{2*r,r},{-r,2*r}}};
    auto angle = square;
    for (unsigned i : {2u,3u}) for (auto& v : angle[i]) v = -v;
    photons legs;
    for (unsigned i=0; i<4; ++i) {
        const unsigned j=(i+reference)%4;
        const auto eps = helicities[i]=='+' ?
            dyad(angle[j],square[i],std::sqrt(2.L)/det(angle[j],angle[i])) :
            dyad(angle[i],square[j],-std::sqrt(2.L)/det(square[i],square[j]));
        legs.push_back({leg::photon,dyad(angle[i],square[i],1),eps});
    }
    return legs;
}

// Scalar box independent of numerator algebra and numerical quadrature.
// Integrating the binomial expansion of (1-s*x0*x2-t*x1*x3)^(-2)
// on the simplex gives (n+1)! j! (n-j)! s^j t^(n-j) / (2n+3)!.
real box(real s, real t) {
    real result=0;
    for (int n=0; n<36; ++n) {
        real weight=std::tgamma(n+2.L)*std::tgamma(n+1.L)/std::tgamma(2*n+4.L);
        for (int j=0; j<=n; ++j) {
            result+=weight*std::pow(s,j)*std::pow(t,n-j);
            if (j<n) weight*=real(j+1)/real(n-j);
        }
    }
    return result;
}

void four_photons(one_loop& engine) {
    const real alpha=charge*charge/(4*pi);
    auto amplitude = [&](const photons& legs, unsigned order=8) {
        return engine.evaluate(legs,order)/(alpha*alpha);
    };
    constexpr real s=1, t=-.2L, u=-.8L;
    const real plus=-16*(box(s,t)+box(s,u)+box(t,u)-.5L);
    // The two mixed-helicity references are from independent scalar
    // bracket pairings, integrated at Gauss orders 14, 16 and 20.
    constexpr real mixed=.2622352481785445L, single=.000514766850249L;
    const auto two_minus=scattering("++--");
    near(amplitude(scattering("++++")),plus,2.e-8L,"++++ scalar boxes");
    near(amplitude(two_minus),mixed,2.e-8L,"++--");
    near(amplitude(scattering("+++-")),single,2.e-9L,"+++-");

    // Move the first leg, change all references and rephase one photon.
    // This probes both signs and complex multilinearity in the polarizations.
    auto changed=scattering("++--",2);
    std::swap(changed[0],changed[2]);
    for (auto& x : changed[1].polarization) x*=I;
    near(amplitude(changed),I*mixed,5.e-8L,"Bose, reference and phase");

    for (unsigned i=0; i<4; ++i) {
        auto ward=two_minus;
        ward[i].polarization=ward[i].p;
        near(amplitude(ward,7),0,5.e-8L,"Ward identity on leg "+std::to_string(i+1));
    }
}

void odd_photons(one_loop& engine) {
    const momentum x={0,1,0,0}, y={0,0,1,0}, z={0,0,0,1};
    // A real, momentum-conserving three-photon point is collinear.
    const photons three={{leg::photon,{.25L,0,0,.25L},x},
                         {leg::photon,{.25L,0,0,.25L},y},
                         {leg::photon,{-.5L,0,0,-.5L},x}};
    const real h=std::sqrt(3.L)/6;
    const photons five={{leg::photon,{.5L,0,0,.5L},x},
                        {leg::photon,{.5L,0,0,-.5L},y},
                        {leg::photon,{-1.L/3,-1.L/3,0,0},z},
                        {leg::photon,{-1.L/3,1.L/6,h,0},z},
                        {leg::photon,{-1.L/3,1.L/6,-h,0},z}};
    near(engine.evaluate(three,3),0,1.e-18L,"three photons");
    near(engine.evaluate(five,3),0,1.e-18L,"five photons");
}

void six_photon_sample(one_loop& engine, bool integrate) {
    // The default checks the integrand. Add --integrate for full quadrature.
    // Directions +z,-z,+x,-x,+y,-y with circular polarizations.
    photons legs={{leg::photon,{.5L,0,0,.5L},{0,1,I,0}},
                  {leg::photon,{.5L,0,0,-.5L},{0,1,-I,0}},
                  {leg::photon,{-.25L,-.25L,0,0},{0,0,1,I}},
                  {leg::photon,{-.25L,.25L,0,0},{0,0,1,-I}},
                  {leg::photon,{-.25L,0,-.25L,0},{0,I,0,1}},
                  {leg::photon,{-.25L,0,.25L,0},{0,-I,0,1}}};
    for (auto& a : legs) for (auto& v : a.polarization) v/=std::sqrt(2.L);
    const std::vector<real> cube={1.L/6,1.L/5,1.L/4,1.L/3,1.L/2};
    // All simplex weights are 1/6. Independently sum the 5! cyclic orders
    // using scalar spinor brackets, replacing each pair of loop insertions
    // (2L.R)(2L.S) by -2 R.S and summing pairings. Each term with j pairs
    // carries (3-j)!/F^(4-j) where F=1-mean[(K-mean(K))^2] and K runs
    // over partial sums in that cyclic order. The contributions with
    // 0,2,4,6 insertions before the closed-line sign and simplex Jacobian
    // are -418.65975894, 338.25914919, 39.02487235, 15.20099237.
    // Only the first five parameters are independent. Each contributes
    // the remainder before its draw, with no factor for the sixth weight.
    constexpr real jacobian=1.L*(5.L/6)*(4.L/6)*(3.L/6)*(2.L/6);
    constexpr real reference=jacobian*26.17474502877748063091810503L;
    const real unit=std::pow(charge,6)/(16*pi*pi);
    near(engine.sample(legs,cube)/unit,reference,5.e-11L,"six-photon sample");
    if(integrate) {
        const auto prepared=engine.prepare(legs);
        if(prepared.cycles()!=120 || prepared.dimension()!=5)
            throw std::runtime_error("Incorrect six-photon integral plan");
        const auto low=prepared.evaluate(8)/unit, high=prepared.evaluate(10)/unit;
        near(low,high,3.e-8L,"six-photon convergence");
        std::cout<<std::setprecision(14)<<"Integrated six photons in units e^6/(16 pi^2)"
                 <<" at orders 8 and 10: "<<low<<" "<<high<<'\n';
        auto ward=legs;
        ward[0].polarization=ward[0].p;
        const auto residual=engine.evaluate(ward,6)/unit;
        near(residual,0,1.e-9L,"six-photon Ward test");
        std::cout<<"Six-photon Ward residual at order 6: "<<residual<<'\n';
    }
    // A spatial rotation preserves the result at fixed integration variables.
    for (auto& a : legs) {
        std::rotate(a.p.begin()+1,a.p.begin()+2,a.p.end());
        std::rotate(a.polarization.begin()+1,a.polarization.begin()+2,a.polarization.end());
    }
    near(engine.sample(legs,cube)/unit,reference,5.e-11L,"rotated six-photon sample");
}
} // namespace

int main(int argc, char** argv) try {
    if (argc!=2 && !(argc==3 && std::string(argv[2])=="--integrate"))
        throw std::invalid_argument("Expected the HEPCAT models directory and optional --integrate");
    const hepcat::model vertices(argv[1],3,"QED",3), trees(argv[1],4,"QED",4);
    one_loop engine(vertices,trees,{1,charge,.1L,20,1});
    odd_photons(engine);
    four_photons(engine);
    six_photon_sample(engine,argc==3);
    std::cout<<"QED photon loops passed for 3, 4 and 5 photons and a 6-photon integrand sample.\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
