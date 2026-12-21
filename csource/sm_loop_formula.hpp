#pragma once

#include "model.hpp"

namespace hepcat::sm_loop {

// A coefficient retains the symbolic integral graph and its external mass
// rules. The formatting hint avoids expanding large common subexpressions.
struct coefficient {
    amp_expression expression;
    bool compact;
    std::string latex() const;
    std::string mathematica() const;
    std::string plain_text() const;
};

// Low-level access for a particular tensor, spin or coupling projection.
// construct_one_loop chooses projections from the external particle list.
coefficient sew_coefficient(const model&, const std::string& projection);

} // namespace hepcat::sm_loop
