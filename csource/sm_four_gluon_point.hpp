#pragma once
#include "sm_four_gluon.hpp"
#include "sm_gluon_fusion_point.hpp"
#include "sm_tensor_event.hpp"

namespace hepcat::sm_loop {
using gluon_color=std::array<std::complex<long double>,3>;
struct four_gluon_spin {
    gluon_color born,ir2,ir,loop;
};
struct four_gluon_rate {
    long double born{};
    std::complex<long double> ir2{},ir{},loop{};
};
struct four_gluon_point {
    std::map<std::string,four_gluon_spin> linear;
    long double uv{};
    four_gluon_spin helicity(const std::array<int,4>&) const;
    four_gluon_rate average() const;
};
four_gluon_rate color_sum(const four_gluon_spin&);
// Color-summed modulus squared of the finite coefficient alone. This
// is the leading square for helicities whose tree vanishes identically.
long double finite_square(const four_gluon_spin&);
four_gluon_spin evaluate_four_gluon_spin(const model&,moment_detail::tensor_event&,
                                         const std::string& spin,long double& uv);
std::vector<four_gluon_point> evaluate_four_gluons(const model&,const ew_inputs&,
    const std::vector<std::pair<long double,long double>>& energy_and_cosine);
} // namespace hepcat::sm_loop
