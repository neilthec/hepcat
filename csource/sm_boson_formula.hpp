#pragma once
#include "sm_loop_products.hpp"
#include "amp_expression.hpp"

namespace hepcat::sm_loop {

// Amputated proper product of open h, A, W, Z dyads or the coefficient
// of a single color delta for two external gluons. Terms requiring an
// internal gluon or IR subtraction are outside this integration rule.
// No wave, phase-space point, mass or integration scale is required.
class boson_formula {
  public:
    boson_formula(const model&,loop_sewing::species,ew_sector=ew_sector::full,
                  const std::string& circulating={});
    std::size_t products() const;
    // The pole and finite part are scalar simplex integrals. Inspect a
    // single product for clarity when their sum would be lengthy.
    amp_expression uv() const;
    amp_expression finite() const;
    amp_expression uv(std::size_t) const;
    amp_expression finite(std::size_t) const;
    product_result evaluate(const std::vector<boson_end>&) const;
    product_result evaluate(const std::vector<boson_end>&,ew_inputs,loop_sewing::integral::settings={}) const;
    product_result evaluate(const std::vector<boson_end>&,ew_inputs,
                            loop_sewing::integral::settings,long double alpha_s) const;
  private:
    struct data;
    std::shared_ptr<const data> storage;
};
}
