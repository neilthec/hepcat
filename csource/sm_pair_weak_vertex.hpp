#pragma once
#include "sm_counterterms.hpp"
#include "sm_two_mass_photon.hpp"
#include <memory>

namespace hepcat::sm_loop {

// One massive boson between the two ends of a fermion line. The neutral
// exchange attaches to the internal fermions. First and second refer to
// the removed denominator next to the left row or the right column.
template<class T> struct weak_vertex_pieces {
    T projected,first,second,both,total;
    // The finite change from continuing the open spin contractions to
    // 4-2 epsilon dimensions, followed by total plus that change.
    T rational,continued;
};
using weak_vertex_terms=weak_vertex_pieces<ct_value>;
struct weak_vertex_expression {
    amp_expression born;
    weak_vertex_pieces<amp_expression> incident,outgoing,neutral,charged,loop;
};
weak_vertex_expression sew_pair_weak_vertices(const model&,const std::string& beam,
                                              const std::string& field,std::array<int,4> helicity);

// Signed amplitudes use four-dimensional external spinors. The tensor
// integrals are dimensionally regulated after the determinant identities.
// These are bare contributions. Other weak vertices, two-point products
// and counterterms are required for a rate.
struct weak_vertex_result {
    // 2 B*V averaged over incident spins and summed over final spins and colors.
    // The line and species splits are alternative ways of grouping the same terms.
    long double born{};
    weak_vertex_terms incident,outgoing,neutral,charged,loop;
    struct spin {
        long double born{};
        weak_vertex_terms incident,outgoing,neutral,charged,loop;
        // Signed amplitudes on each line before grouping the two sectors.
        struct by_exchange {weak_vertex_terms neutral,charged;};
        by_exchange initial,final;
    };
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
};

class weak_vertex_pair {
  public:
    weak_vertex_pair(const model&,const std::string& beam,const std::string& field,ew_inputs);
    weak_vertex_result evaluate(long double s,long double cosine) const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
} // namespace hepcat::sm_loop
