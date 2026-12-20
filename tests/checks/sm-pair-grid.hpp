#pragma once
#include "loop_integral.hpp"
#include "sm_pair_photon_kernel.hpp"
// The cuts and angular grid match the independent MadGraph reference.
namespace hepcat::sm_loop::grid {
template<class Kernel> pair_photon_terms<long double> hard(const Kernel& k,unsigned order,unsigned nphi,long double velocity=1) {
    using R=long double;
    const R pi=std::acos(-1.L);
    pair_photon_terms<R> p{};
    const R W=1-4*k.m*k.m/k.s;
    const auto rule=loop_sewing::integral::unit_rule(order);
    for (auto [t,wt]:rule) {
        const R r=.1L+.8L*t,b=std::sqrt((1-r)*W/(1-r*W));
        const R weight=.64L*wt*W*W*r*b/(256*pi*pi*pi*nphi*velocity);
        for (auto [u,wu]:rule) {
            const R x=k.s*r*W*(1-b*(2*u-1))/2;
            for (auto [v,wv]:rule) for (unsigned j=0;j<nphi;++j) {
                const auto a=k(x,k.s*r*W-x,.8L*(2*v-1),2*pi*(j+.5L)/nphi);
                const R w=weight*wu*wv;
                p.total+=a.total*w;
                p.initial+=a.initial*w;
                p.final+=a.final*w;
                p.interference+=a.interference*w;
            }
        }
    }
    return p;
}
} // namespace hepcat::sm_loop::grid
