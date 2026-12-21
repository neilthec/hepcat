#pragma once
#include "sm_loop_products.hpp"
#include <iosfwd>

namespace hepcat::sm_loop {
// Equal internal masses, C0 or D0. The invariants are given in cyclic
// order followed by the two diagonals for D0. Mass argument is squared.
using scalar_master = std::function<std::complex<long double>(
    const std::vector<long double>&,long double)>;
struct higgs_kinematics {
    long double s12{},s13{},s14{};
};

// All external Higgs legs are on shell. Define the formula before choosing
// numerical inputs or an integration provider. Keep D until after reduction.
class higgs_formula {
  public:
    higgs_formula(const model&,unsigned multiplicity,ew_sector=ew_sector::full);
    amp_expression tree() const;
    amp_expression bare() const;
    amp_expression counterterm() const;
    amp_expression renormalized() const; // one-loop correction, excluding the tree
    amp_expression contribution(const std::string& particle) const;
    boson_loops::higgs_result evaluate(ew_inputs,higgs_kinematics,scalar_master = {},
                                      unsigned order=20, long double deformation=0) const;
    // Emit the exact expression as arithmetic on a scalar integral provider.
    void write_cpp(std::ostream&) const;
  private:
    struct data;
    std::shared_ptr<const data> storage;
};
} // namespace hepcat::sm_loop
