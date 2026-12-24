#pragma once
#include <memory>
#include "sm_neutral_boson.hpp"
#include "sm_gluon_fusion_point.hpp"

namespace hepcat::sm_loop {
// Use the same spin rotation for spin-one beams. There is no color sum.
struct neutral_point : fusion_point {
    long double averaged() const;
};
// Prepare the symbolic coefficients once for integrations. The elementary
// model must outlive the kernel. Tensor integrals belong to a single event.
class neutral_boson_kernel {
    struct state;
    std::shared_ptr<const state> p;
public:
    neutral_boson_kernel(const model&,const std::string& key,const ew_inputs&);
    neutral_point evaluate(long double energy,long double cosine) const;
};
neutral_point evaluate_neutral_bosons(const model&,const std::string& key,
                                     long double energy,long double cosine,const ew_inputs&);
} // namespace hepcat::sm_loop
