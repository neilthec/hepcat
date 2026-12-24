#pragma once
#include <memory>
#include "sm_neutral_elastic.hpp"
#include "sm_neutral_boson_point.hpp"
#include <complex>

namespace hepcat::sm_loop {
struct neutral_spin {
    std::complex<long double> born,loop,ir;
};
struct neutral_interference {
    long double born;
    std::complex<long double> interference,ir;
};
struct neutral_elastic_point {
    neutral_point born,loop,soft;
    long double uv{};
    neutral_spin helicity(const std::array<int,4>&) const;
    neutral_interference average() const;
};
// Prepare the symbolic coefficients once for integrations. The elementary
// model must outlive the kernel. Tensor integrals belong to a single event.
class neutral_elastic_kernel {
    struct state;
    std::shared_ptr<const state> p;
public:
    neutral_elastic_kernel(const model&,const std::string& key,const ew_inputs&);
    neutral_elastic_point evaluate(long double energy,long double cosine) const;
};
neutral_elastic_point evaluate_neutral_elastic(const model&,const std::string& key,
                                              long double energy,long double cosine,const ew_inputs&);
} // namespace hepcat::sm_loop
