#pragma once
#include "sm_ww_current.hpp"

namespace hepcat::sm_loop {
// Proper bosonic vertices at the outgoing W pair. The first three
// entries are triangles, the last two contain a local four-point end.
template<class V> struct ww_outgoing_terms {
    ww_vertex<V> photon,weak,mixed,pair,single;
    V loop;
};
struct ww_outgoing_expression : ww_outgoing_terms<amp_expression> {
    amp_expression born;
};
ww_outgoing_expression sew_ww_outgoing(const model&,const std::string& beam,ww_spins);

struct ww_outgoing_result : ww_outgoing_terms<ct_value> {
    long double born{};
    struct spin : ww_outgoing_terms<ct_value> {long double born{};};
    std::array<spin,36> amplitudes{};
    spin helicity(ww_spins) const;
};
class ww_outgoing {
  public:
    ww_outgoing(const model&,const std::string& beam,ew_inputs);
    ww_outgoing_result evaluate(long double s,long double cosine) const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
} // namespace hepcat::sm_loop
