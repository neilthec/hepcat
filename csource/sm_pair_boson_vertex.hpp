#pragma once
#include "sm_counterterms.hpp"
#include "sm_two_mass_photon.hpp"
#include <memory>

namespace hepcat::sm_loop {

// The projected coefficient retains only dual spinor contractions on
// vector links, including the spectator. It is a diagnostic, not a cut.
template<class T> struct boson_vertex_pieces {
    T projected,total,rational,continued;
};
using boson_vertex_terms=boson_vertex_pieces<ct_value>;
struct boson_vertex_expression {
    amp_expression born;
    boson_vertex_pieces<amp_expression> incident,outgoing,neutral,charged,loop;
};
boson_vertex_expression sew_pair_boson_vertices(const model&,const std::string& beam,
                                               const std::string& field,std::array<int,4> helicity);

// Massive boson pairs joined to one internal fermion. Contributions
// to a bare amplitude, with a separate finite angular correction.
struct boson_vertex_result {
    long double born{};
    boson_vertex_terms incident,outgoing,neutral,charged,loop;
    struct spin {
        long double born{};
        boson_vertex_terms incident,outgoing,neutral,charged,loop;
        struct by_exchange {boson_vertex_terms neutral,charged;};
        by_exchange initial,final;
    };
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
};

class boson_vertex_pair {
  public:
    boson_vertex_pair(const model&,const std::string& beam,const std::string& field,ew_inputs);
    boson_vertex_result evaluate(long double s,long double cosine) const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
} // namespace hepcat::sm_loop
