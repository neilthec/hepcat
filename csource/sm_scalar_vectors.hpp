#pragma once
#include "sm_loop_products.hpp"
#include <filesystem>
#include "amp_expression.hpp"

namespace hepcat::sm_loop {
// Equal massive vector poles and a neutral scalar pole, all incoming.
// The longitudinal projection uses k=+i sqrt(M^2-Mh^2/4). The transverse
// projection uses the same real unit transverse axis for both vectors.
struct scalar_vector_formula {
    std::string vector;
    ew_sector sector;
    amp_expression tree,proper,shift,loop;
};
scalar_vector_formula sew_scalar_vectors(const model&,const std::string& vector,
    bool longitudinal,ew_sector=ew_sector::full);
struct scalar_vector_result {
    ct_value proper,shift,total;
};
scalar_vector_result evaluate_scalar_vectors(const scalar_vector_formula&,const model&,ew_inputs);
void write_scalar_vectors_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
