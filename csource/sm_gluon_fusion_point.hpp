#pragma once
#include "sm_gluon_fusion.hpp"
#include "sm_ew.hpp"
#include <complex>
#include <map>
#include <memory>

namespace hepcat::sm_loop {
// The tensor integral backend is needed for numerical evaluation only.
struct fusion_point {
    using value=std::complex<long double>;
    std::array<std::string,4> axes;
    std::map<std::string,value> linear;
    // Color trace 8 divided by the initial spin and color multiplicity.
    unsigned divisor=32;
    value helicity(std::array<int,4>) const;
    long double averaged() const;
};
// Prepare all linear projections once for a sequence of phase-space
// points. Only the symbolic terms survive a change of energy or angle.
// The elementary model must outlive this kernel.
class gluon_fusion_kernel {
    struct state;
    std::shared_ptr<const state> p;
public:
    gluon_fusion_kernel(const model&,const std::string& key,const ew_inputs&,long double alpha_s);
    fusion_point evaluate(long double energy,long double cosine) const;
};
fusion_point evaluate_gluon_fusion(const model&,const std::string& daughters,
                                   long double energy,long double cosine,
                                   const ew_inputs&,long double alpha_s);
} // namespace hepcat::sm_loop
