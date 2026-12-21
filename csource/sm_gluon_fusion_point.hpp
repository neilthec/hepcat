#pragma once
#include "sm_gluon_fusion.hpp"
#include "sm_ew.hpp"
#include <complex>
#include <map>

namespace hepcat::sm_loop {
// The tensor integral backend is needed for numerical evaluation only.
struct fusion_point {
    using value=std::complex<long double>;
    std::array<std::string,4> axes;
    std::map<std::string,value> linear;
    value helicity(std::array<int,4>) const;
    long double averaged() const;
};
fusion_point evaluate_gluon_fusion(const model&,const std::string& daughters,
                                   long double energy,long double cosine,
                                   const ew_inputs&,long double alpha_s);
} // namespace hepcat::sm_loop
