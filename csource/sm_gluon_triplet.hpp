#pragma once
#include "sm_gluon_cut.hpp"
#include <array>
#include <filesystem>
#include <map>

namespace hepcat::sm_loop {
// Exactly null, complex three-point kinematics, in the conserved color
// current convention. This prescription does not define a collinear limit.
struct gluon_triplet_formula {
    amp_expression strong,proper,shift,kinetic,cubic;
    std::map<std::string,std::pair<amp_expression,amp_expression>> quarks;
};
struct gluon_triplet_result {
    long double strong;
    ct_value proper,shift,kinetic,cubic;
    std::map<std::string,std::pair<ct_value,ct_value>> quarks;
};
struct gluon_triplet_spin {
    amp_expression tree,proper,shift,loop;
};
struct gluon_triplet_amplitude {
    ct_value proper,shift,total;
};
gluon_triplet_formula sew_gluon_triplet(const model&);
gluon_triplet_result evaluate_gluon_triplet(const gluon_triplet_formula&,const model&,ew_inputs,long double);
gluon_triplet_result evaluate_gluon_triplet(const gluon_triplet_formula&,const model&);
// Color-stripped coefficient of f^{abc} in all-incoming order.
// The sign of each helicity is +1 or -1. On the angle (square)
// branch provide the three nonvanishing cyclic angle (square) brackets.
gluon_triplet_spin gluon_triplet_spinors(const gluon_triplet_formula&,std::array<int,3>);
gluon_triplet_amplitude gluon_triplet_project(const gluon_triplet_result&,std::array<int,3>,
                                             bool angle,std::array<ct_value::number,3>);
void write_gluon_triplet_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
