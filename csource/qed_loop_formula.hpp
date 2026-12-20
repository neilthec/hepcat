#pragma once
#include "qed_loop_amplitude.hpp"
#include <iosfwd>

namespace hepcat::qed_loop {

// A scalar moment of the shifted loop. The four powers are the entries
// of the two-by-two dyad, in row-major order. The coefficient includes
// the trace contractions and Gamma factor. The common simplex weight,
// statistics, coupling and boundary terms are applied once per cycle.
struct moment {
    unsigned trace;
    std::array<unsigned char,4> powers;
    value coefficient;
};
struct sewn_terms {
    std::vector<moment> terms;
    value local{}; // subtraction for a closed four-link product
    // For two links these multiply the three subtracted bubble functions.
    value A{}, B{}, Pi{};
};

// Numerical interface of a generated header. The reader supplies the
// physical external states, not loop spinors or a tree catalogue of answers.
prepared_loop integrate_formula(const one_loop&,const std::vector<external>&,
                                const std::vector<sewn_terms>&);

// Build once with particle labels only. Both the displayed formula and
// the executable coefficients are read from the same exact expression.
class loop_formula {
  public:
    explicit loop_formula(std::vector<leg>);
    std::size_t cycles() const;
    amp_expression cycle_expression(std::size_t) const;
    std::string mathematica() const;
    std::string latex() const;
    void write_cpp(std::ostream&) const;
    prepared_loop prepare(const one_loop&,const std::vector<external>&) const;
  private:
    struct data;
    std::shared_ptr<const data> storage;
};

} // namespace hepcat::qed_loop
