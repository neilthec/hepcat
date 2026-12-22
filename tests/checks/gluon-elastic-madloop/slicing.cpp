// Check that the finite sum is stable under independent changes of
// both slicing cutoffs. Only the hard term needs statistical sampling.
// The Born and virtual terms do not change when we vary the cutoffs.
#include "gluon_jets.hpp"
#include <iomanip>
#include <iostream>
#include <utility>

int main() {
    using namespace hepcat::sm_loop::gluon_jets;
    settings s{500, .8L, .0992879358956919L, 91.29214308315318L, 91.29214308315318L};
    auto narrow=s;
    narrow.radius=.001L;
    try {
        narrow.check();
        throw std::runtime_error("Accepted a collinear slice wider than the jet resolution");
    } catch (const std::invalid_argument&) {}
    const auto unit=error_pb(s,{0,1});
    if (std::abs(unit*32*pi*s.roots*s.roots/s.cut-389379338.L)>1.e-6L)
        throw std::runtime_error("Inconsistent jet uncertainty units");
    constexpr unsigned draws = 8388608;
    unsigned seed = 17381;
    std::cout << "delta_s\tdelta_c\tseed\tunresolved\thard\tsum\tsampling_error\n";
    for (auto pair : {std::pair<real,real>{.001L,1.e-6L}, {.002L,1.e-6L}, {.0005L,1.e-6L},
                      {.001L,2.e-6L}, {.001L,5.e-7L}, {.0005L,2.5e-7L}}) {
        s.soft = pair.first;
        s.collinear = pair.second;
        const auto u = mean_counterterm(s);
        const auto h = hard(s,draws,seed);
        std::cout << std::setprecision(13) << s.soft << '\t' << s.collinear << '\t' << seed << '\t'
                  << u << '\t' << h.value << '\t' << h.value+u << '\t' << h.error << std::endl;
        seed += 147;
    }
}
