#pragma once
#include "sm_counterterms.hpp"
#include "sm_ew.hpp"
#include "sm_pair_integrals.hpp"
#include <map>
#include <memory>

namespace hepcat::sm_loop::moment_detail {
// One event and scale. Polarization changes the coefficients but never
// the integral table. These maps are bounded by the event's cuts.
struct tensor_tables {
    using R=long double;
    std::map<std::vector<R>,pair_tensor> low;
    std::map<std::vector<R>,pair_moments> higher;
    std::map<std::pair<R,R>,std::array<ct_value::number,2>> triangles;
};
// Import the exact expression once. No numerical bindings are stored
// in this object, so it may be shared among events, spins and scales.
class prepared_tensor {
    struct source;
    std::shared_ptr<const source> p;
public:
    explicit prepared_tensor(const amp_expression&);
    const Algebra& algebra() const;
    std::uint32_t root() const;
};
// The integral library has already removed (4 pi)^eps / Gamma(1-eps).
// Keep the double pole separate from a single IR
// pole so that multiplying by a polynomial in D remains unambiguous.
struct tensor_laurent {
    ct_value::number uv{},ir2{},ir{},finite{};
};
class tensor_event {
    const model& sm;
    ew_inputs in;
    long double s,z,alpha_s;
    tensor_tables tables;
public:
    tensor_event(const model& m,ew_inputs params,long double square,long double cosine,long double strong)
        :sm(m),in(params),s(square),z(cosine),alpha_s(strong) {}
    tensor_laurent evaluate_laurent(const amp_expression&,const std::map<std::string,ew_term>& shifts={},
                                   const std::map<std::string,long double>& inputs={});
    tensor_laurent evaluate_laurent(const prepared_tensor&,const std::map<std::string,ew_term>& shifts={},
                                   const std::map<std::string,long double>& inputs={});
    ct_value evaluate(const amp_expression&);
    ct_value evaluate(const amp_expression&,const std::map<std::string,ew_term>& shifts);
    ct_value evaluate(const prepared_tensor&,const std::map<std::string,ew_term>& shifts={},
                      const std::map<std::string,long double>& inputs={});
};
} // namespace hepcat::sm_loop::moment_detail
