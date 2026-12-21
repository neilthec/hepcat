#pragma once
#include "loop_integral.hpp"
#include "loop_sewing.hpp"
#include "sm_counterterms.hpp"

namespace hepcat::sm_loop {
using loop_dyad = loop_sewing::integral::dyad;
struct boson_end {
    std::string field;
    loop_dyad p;             // all incoming
    loop_dyad polarization;  // ignored for a scalar
};
struct product_options {
    unsigned order = 16;
    long double deformation = 0;
    std::size_t max_samples = 2000000;
    ew_sector sector = ew_sector::full;
    // Optional diagnostic projection. Use the particle name, e.g. t, not T.
    std::string circulating;
};
struct product_result {
    loop_sewing::integral::result loop; // includes all weights and 1/(16 pi^2)
    std::size_t products = 0;
};

// A polynomial spin sum is contracted before the integration. No loop
// particle is assigned an off-shell spinor. This API returns amputated
// coefficients with specified open dyads, without an external phase.
class boson_loops {
  public:
    explicit boson_loops(const model& m):boson_loops(m,model_ew_inputs(m),model_alpha_s(m)) {}
    boson_loops(const model& m,ew_inputs in):boson_loops(m,in,model_alpha_s(m)) {}
    boson_loops(const model&,ew_inputs,long double alpha_s);
    product_result proper(const std::vector<boson_end>&, product_options = {}) const;
    // Connected all-Higgs product, including the internal two-point
    // insertions. The tree variation supplies the on-shell counterterms.
    struct higgs_result {
        product_result bare;
        ct_value counterterm; // includes tree
        ct_value total;       // tree and loop including the counterterm
    };
    higgs_result higgs(const std::vector<loop_dyad>&,product_options = {}) const;
  private:
    model sm;
    loop_sewing::planner generate;
    ew_inputs input;
    long double alpha_s;
    product_result evaluate(const std::vector<boson_end>&,product_options,bool) const;
};
} // namespace hepcat::sm_loop
