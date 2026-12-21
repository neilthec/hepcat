#pragma once
#include "sm_pair_exchange.hpp"
#include "sm_massive_current.hpp"
#include "sm_pair_photon_algebra.hpp"

namespace hepcat::sm_loop::pair_detail {
using projection_scalar=photon_detail::scalar;
struct bridge_factors {
    projection_scalar coupling,transverse,dyad;
};
bridge_factors matter_transfer(Algebra&,const model&,projection_scalar);
bridge_factors boson_transfer(Algebra&,const model&,projection_scalar);
massive_current_formula transfer_vertex(const model&,const std::string& field,
                                       const std::string& partner,const std::string& boson,
                                       bool longitudinal,bool gluon=false);
exchange_pair_expression charged_exchange(const model&,const std::string& beam,
                                          const std::string& field,std::array<int,4> h);
} // namespace hepcat::sm_loop::pair_detail
