// Signed renormalized one-loop tests. All reference numbers are in units
// m = 1, with the coupling and 1/(16 pi^2) stripped as indicated below.
// The tests need only the HEPCAT models. They never read saved amplitudes.
#include "qed_loop_amplitude.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using hepcat::model;
using namespace hepcat::qed_loop;

constexpr real pi = 3.141592653589793238462643383279502884L;
constexpr real charge = 0.6L;
constexpr real loop_unit = charge*charge/(16*pi*pi);
constexpr value I{0,1};

momentum reversed(momentum p) {
    for (auto& component : p) component = -component;
    return p;
}

// Electron spin 0 (1) is up (down) along z at rest. At a physical incoming
// endpoint take column spin of (p_i+1)/sqrt(2*(p^0+1)). For an outgoing
// electron take row spin with i reversed, and cross its momentum only.
// This analytically continues to complex p, without conjugating p.
external electron(momentum p, unsigned spin, bool outgoing = false) {
    external state{outgoing ? leg::positron : leg::electron, outgoing ? reversed(p) : p};
    const value norm = std::sqrt(2.L*(p[0]+1.L));
    for (unsigned i = 0; i < 2; ++i) {
        const real sign = (i == 1) != outgoing ? 1.L : -1.L;
        state.wave[i][spin] = (p[0]+1.L+(spin == 0 ? sign : -sign)*p[3])/norm;
        const value iy = (spin == 0) != outgoing ? I*p[2] : -I*p[2];
        state.wave[i][1-spin] = sign*(p[1]+iy)/norm;
    }
    return state;
}

external photon(momentum p, momentum polarization) {
    return {leg::photon,p,polarization};
}

struct comparisons {
    unsigned count = 0, failed = 0;
    real largest = 0;
    void check(const char* label, value actual, value expected, real tolerance) {
        ++count;
        const real error = std::abs(actual-expected);
        largest = std::max(largest,error);
        if (error <= tolerance) return;
        ++failed;
        std::cerr << std::setprecision(16) << label << " expected " << expected
                  << ", got " << actual << ", absolute error " << error << '\n';
    }
};

void vertex_tests(one_loop& loop, comparisons& tests) {
    auto vertex = [&](external in, external out, momentum q, momentum probe) {
        return loop.evaluate({in,out,photon(q,probe)},18)/(-charge*loop_unit);
    };

    // Breit frame, s = q^2 = -9/4, lambda = 1/2. The two independent scalar
    // form factors come from integrating over x,y>=0, x+y<=1 with z=1-x-y.
    // D_s=(x+y)^2+z/4-s*x*y, B_s=1-4*z+z^2+s*(1-x)*(1-y).
    // Electric: 2 int (log(D_0/D_s) + B_s/D_s - B_0/D_0).
    // Magnetic: 4 int z*(1-z)/D_s. The tree charge is already subtracted.
    constexpr real electric = -2.115430593663622L, magnetic = .626533712583389L;
    const momentum p{1.25L,0,0,-.75L}, pp{1.25L,0,0,.75L}, q{0,0,0,1.5L};
    const auto up = electron(p,0), down = electron(p,1), out = electron(pp,0,true);
    tests.check("Electric form factor",vertex(up,out,q,{1,0,0,0}),
                2*electric-1.125L*magnetic,2e-9L);
    tests.check("Transverse spin flip",vertex(down,out,q,{0,0,1,0}),
                I*1.5L*(electric+magnetic),2e-9L);
    tests.check("On-shell Ward identity",vertex(up,out,q,q),0,2e-9L);

    // A null photon at complex momenta, so both electrons remain on shell.
    // Only the magnetic term survives, with spin coefficient 2. Its scalar
    // value is 4 int_0^1 t^2(1-t) / (t^2 + (1-t)/4) dt.
    tests.check("Real photon magnetic moment",
                vertex(electron({1,0,0,0},1),electron({1,1,I,0},0,true),
                       {0,1,I,0},{1,0,0,1}),
                2*.76657911438065420001L,2e-9L);

    // A nonzero Ward check. Select a single angle-angle component rather
    // than multiplying by on-shell wavefunctions. The two-point difference
    // is 4 int_0^1 log(X(-.74)/X(-.38)) dt, X(s)=t+(1-t)/4-t(1-t)s.
    external first{leg::electron,{.6L,.3L,-.8L,.1L}};
    external last{leg::positron,{-.2L,-.5L,-.2L,.7L}};
    first.wave[0][0] = last.wave[0][0] = 1;
    const momentum transfer{-.4L,.2L,1,-.8L};
    tests.check("Off-shell Ward identity",vertex(first,last,transfer,transfer),
                .34945669707584406929L,2e-9L);
}

void compton_tests(one_loop& loop, comparisons& tests) {
    // Electron initially at rest, incoming photon along z and outgoing
    // photon along x. Both intermediate invariants (3/2, 3/5) are below
    // the regulated threshold 9/4. The second polarization is outgoing.
    const momentum k{.25L,0,0,.25L}, l{-.2L,-.2L,0,0};
    const auto up = electron({1,0,0,0},0), down = electron({1,0,0,0},1);
    const auto out = electron({1.05L,-.2L,0,.25L},0,true);
    const real c = 1/std::sqrt(2.L);
    const auto a = photon(k,{0,c,I*c,0});
    const auto b = photon(l,{0,0,-I*c,-c});
    const auto opposite = photon(l,{0,0,I*c,-c});
    auto amplitude = [&](external in, external first, external second) {
        return loop.evaluate({in,out,first,second},18)/(-charge*charge*loop_unit);
    };

    // Reference calculation: independently integrate the constant through
    // cubic moments of the shifted box on a unit cube with 28 Gauss nodes
    // per axis. Add both renormalized vertex insertions and the electron
    // two-point insertion for each order before summing the orders.
    const value same = amplitude(up,a,b);
    tests.check("Compton ++",same,-.208504545102256L,2e-8L);
    tests.check("Compton +-",amplitude(up,a,opposite),.108375229700905L,2e-8L);
    tests.check("Compton spin flip",amplitude(down,a,b),-.234148170921057L,2e-8L);
    tests.check("Photon exchange",amplitude(up,b,a),same,2e-8L);
    tests.check("Compton incoming Ward identity",amplitude(up,photon(k,k),b),0,2e-8L);
    tests.check("Compton outgoing Ward identity",amplitude(up,a,photon(l,l)),0,2e-8L);
}

void four_electron_tests(one_loop& loop, comparisons& tests) {
    // lambda = 1 on the cycle. Hard exchange photons are massless.
    // Continue the spatial momenta below threshold with E^2 + |h|^2 = 1.
    auto state = [](real energy_squared, real cosine) {
        const real E = std::sqrt(energy_squared);
        const value h = I*std::sqrt(1-energy_squared);
        const value x = h*std::sqrt(1-cosine*cosine), z = h*cosine;
        return std::vector<external>{
            electron({E,0,0,h},0), electron({E,0,0,-h},1),
            electron({E,x,0,z},0,true), electron({E,-x,0,-z},1,true)};
    };
    auto amplitude = [&](const std::vector<external>& legs) {
        return loop.evaluate(legs,16)/(charge*charge*loop_unit);
    };

    // Independent beta-function series for the scalar box moments:
    // F=1-W, W=a(1-a)+s*x1*x3+t*x0*x2, a=x1+x3. Expand F^-1 and
    // F^-2 through W^48 and integrate each monomial on the simplex.
    // At s=t=u=4/3 the three signed contributions below are respectively
    // vertex plus polarization, direct box and crossed box. Both charged
    // pairings have already been combined, with their Fermi sign.
    constexpr real dressing = -2.442805632678585L;
    constexpr real direct = 4.382106503569776L;
    constexpr real crossed = 6.596069934039111L;
    tests.check("Four-electron symmetric point",amplitude(state(1.L/3,0)),
                dressing+direct+crossed,2e-8L);

    // Different transfers expose interchanged denominators. Recompute
    // both exchanges from the complete crossed external states.
    auto legs = state(.39L,.6L);
    const value original = amplitude(legs);
    tests.check("Four-electron unequal transfers",original,.49585988614895L,2e-8L);
    std::swap(legs[0],legs[1]);
    tests.check("Initial electron exchange",amplitude(legs),-original,2e-8L);
    std::swap(legs[0],legs[1]);
    std::swap(legs[2],legs[3]);
    tests.check("Final electron exchange",amplitude(legs),-original,2e-8L);
}

void above_threshold(one_loop& loop, comparisons& tests) {
    // Physical e- e- -> e- e-, up down -> up down. With s=7 the two
    // electrons can go on shell. The other invariants are negative.
    const real E = std::sqrt(1.75L), h = std::sqrt(.75L), cosine = -.35L;
    const real x = h*std::sqrt(1-cosine*cosine), z = h*cosine;
    const auto prepared = loop.prepare({
        electron({E,0,0,h},0), electron({E,0,0,-h},1),
        electron({E,x,0,z},0,true), electron({E,-x,0,-z},1,true)});

    // A real integral crossing the singular surface cannot supply the
    // absorptive part. Ensure this is reported rather than silently summed.
    bool rejected = false;
    try {
        (void)prepared.evaluate(8,0);
    } catch (const std::domain_error&) {
        rejected = true;
    }
    if (!rejected) throw std::runtime_error("Accepted an undeformed integral across the cut");

    // Independent reference from scalar box moments, rotating the ratio
    // of photon to electron parameters by exp(-i*pi/4) and deforming the
    // electron split b -> b+i*b*(1-b)*(1-2*b). The imaginary part was also
    // checked by integrating two on-shell tree amplitudes over the cut.
    const value expected{51.07291123988888L,107.73045379021472L};
    const real normalization = charge*charge*loop_unit;
    tests.check("Physical four-electron cut",prepared.evaluate(52,3.5L)/normalization,
                expected,2e-8L);
    tests.check("Physical four-electron second contour",prepared.evaluate(64,3.8L)/normalization,
                expected,1e-9L);
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("Expected the HEPCAT models directory");
    const model vertices(argv[1],3,"QED",3), trees(argv[1],4,"QED",4);
    one_loop light(vertices,trees,{1,charge,.5L,8,1});
    one_loop equal(vertices,trees,{1,charge,1,8,1});
    comparisons tests;
    vertex_tests(light,tests);
    compton_tests(light,tests);
    four_electron_tests(equal,tests);
    above_threshold(light,tests);
    std::cout << tests.count << " charged QED one-loop checks, " << tests.failed
              << " failed. Largest absolute error in stripped coefficients "
              << std::setprecision(5) << tests.largest << '\n';
    return tests.failed ? 1 : 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
