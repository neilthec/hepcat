#pragma once
#include "sm_neutral_boson.hpp"
#include "sm_gluon_fusion_point.hpp"

namespace hepcat::sm_loop {
// Use the same spin rotation for spin-one beams. There is no color sum.
struct neutral_point : fusion_point {
    long double averaged() const;
};
neutral_point evaluate_neutral_bosons(const model&,const std::string& key,
                                     long double energy,long double cosine,const ew_inputs&);
} // namespace hepcat::sm_loop
