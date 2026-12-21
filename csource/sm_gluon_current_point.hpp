#pragma once
#include "sm_gluon_current.hpp"
#include "sm_gluon_fusion_point.hpp"
#include <utility>

namespace hepcat::sm_loop {
struct gluon_current_point {
    fusion_point symmetric,antisymmetric;
    using value=std::complex<long double>;
    std::array<value,2> helicity(std::array<int,4> h) const {
        return {symmetric.helicity(h),antisymmetric.helicity(h)};
    }
    static long double color_sum(std::array<value,2> a) {
        return (40.L/3)*std::norm(a[0])+24*std::norm(a[1]);
    }
    long double averaged() const {
        return (5.L/3)*symmetric.averaged()+3*antisymmetric.averaged();
    }
};
// Reuse the spin formula across the points and the moment tables across
// spin choices. Pass center-of-mass energies in GeV and scattering cosines.
std::vector<gluon_current_point> evaluate_gluon_current(const model&,const std::string&,
    const std::vector<std::pair<long double,long double>>&,const ew_inputs&,long double alpha_s);
} // namespace hepcat::sm_loop
