#pragma once
#include "sm_counterterms.hpp"
#include "sm_ew.hpp"

namespace hepcat::sm_loop {

// PT inverse coefficient between conserved color currents, per color
// delta. The exchange correction is -Pi. The B moments in each formula
// contain the UV pole and the MS-bar finite part. The invariant LoopS
// is nonzero. This does not specify an external gluon field residue.
struct gluon_two_formula {
    amp_expression gauge, quarks, total;
};
struct gluon_two_result {
    ct_value gauge, quarks, total;
};

// Use the elementary model with a massless SU(3) octet. All charged
// quark masses enter, with no decoupling or running of the supplied g_s.
long double model_alpha_s(const model&);
gluon_two_formula sew_gluon_two(const model&);
gluon_two_result gluon_two(const model&,long double s,long double scale,long double alpha_s);
gluon_two_result gluon_two(const model&,long double s);

// Evaluate a saved expression with the same LoopB moments as the other
// two-point formulas. The model supplies all quark masses.
ct_value evaluate_gluon_two(const amp_expression&,const model&,long double s,
                           long double scale,long double alpha_s);

} // namespace hepcat::sm_loop
