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
// Coefficient of (X.q)(Y.p)/M^2 for polarizations X and Y of p and q.
scalar_vector_formula sew_scalar_vector_momentum(const model&,const std::string& vector,
                                                ew_sector=ew_sector::full);
struct vector_triplet_formula {
    std::string spin;
    ew_sector sector;
    amp_expression tree,proper,shift,loop;
};
// Z at rest. The outgoing W- moves along +z and W+ along -z.
vector_triplet_formula sew_vector_triplet(const model&,const std::string& spin,
                                          ew_sector=ew_sector::full);
// Photon at a nonzero complex null transfer between massive vector poles.
vector_triplet_formula sew_photon_triplet(const model&,const std::string& spin,
                                         ew_sector=ew_sector::full);
// Corrections only. The tree values are (1,2,0) and (2,-1).
struct static_vector_formula {
    ew_sector sector;
    amp_expression f1,f2,f3,dipole,quadrupole;
};
struct static_vector_result {
    ct_value f1,f2,f3,dipole,quadrupole;
};
static_vector_formula sew_static_vector(const model&,ew_sector=ew_sector::full);
static_vector_result evaluate_static_vector(const static_vector_formula&,const model&,ew_inputs);
void write_static_vector_spinas(const model&,const std::filesystem::path&);
struct scalar_vector_result {
    ct_value proper,shift,total;
};
scalar_vector_result evaluate_scalar_vectors(const scalar_vector_formula&,const model&,ew_inputs);
scalar_vector_result evaluate_vector_triplet(const vector_triplet_formula&,const model&,ew_inputs);
void write_vector_triplet_spinas(const model&,const std::filesystem::path&);
void write_scalar_vectors_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
