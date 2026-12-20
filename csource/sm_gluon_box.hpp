#pragma once

#include "amp_expression.hpp"
#include <array>
#include <complex>

namespace hepcat::sm_loop {

// Four gluons in cyclic order, h=+1 or -1 on every leg. All external
// momenta are incoming. Strip powers of g_s and the color tensor.
struct gluon_box_formula {
    amp_expression adjacent; // product of corners 1 and 2 on the cut
    amp_expression cut;      // four corners, one scalar orientation
    amp_expression finite;   // integrated gluon primitive, both orientations
};
gluon_box_formula same_helicity_box(int h=1);

struct box_spinors {
    using spinor=std::array<std::complex<long double>,2>;
    spinor angle, square; // the two columns of spinor data for one leg
};
// HEPCAT spinors in a momentum-conserving chart, possibly complex.
std::complex<long double> same_helicity_box_amplitude(const std::array<box_spinors,4>&,
                                                       int h=1);
// For real momenta with unit-normalized little-group phases only.
// No initial averages, final symmetry factor or helicity sum.
long double same_helicity_box_squared(int h=1);

} // namespace hepcat::sm_loop
