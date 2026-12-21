#pragma once
#include "sm_ww_current.hpp"

namespace hepcat::sm_loop {
// Charged lepton annihilation to a stable W pair. The four groups
// separate by length of the open fermion line. The contact group
// has a local end at which both W bosons meet. All the groups are
// available for independent checks. Only their full parts enter boxes.
template<class V> struct ww_virtual_terms {
    ww_vertex<V> one,two,three,contact;
    V boxes;
    V loop; // renormalized virtual amplitude, including the soft pole
};
struct ww_virtual_expression : ww_virtual_terms<amp_expression> {
    amp_expression born;
};
ww_virtual_expression sew_ww_virtual(const model&,const std::string& beam,ww_spins);

struct ww_virtual_result : ww_virtual_terms<ct_value> {
    // Averages contain 2 B*V. The per-spin entries contain V itself.
    long double born{};
    struct spin : ww_virtual_terms<ct_value> {long double born{};};
    std::array<spin,36> amplitudes{};
    spin helicity(ww_spins) const;
};
class ww_virtual {
  public:
    ww_virtual(const model&,const std::string& beam,ew_inputs);
    ww_virtual_result evaluate(long double s,long double cosine) const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
} // namespace hepcat::sm_loop
