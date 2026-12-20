#pragma once

#include "sm_ww_closed.hpp"

namespace hepcat::sm_loop {

// Two orientations of the charged current plus the intervening Weyl
// link, and the on-shell shifts assigned to this tree exchange.
// This block must be combined with the other virtual terms. In
// particular neither the UV nor the soft pole is discarded.
template<class V> struct ww_vertex {
    V projected; // dual product alone, before the angular continuation
    V full;      // massive spin sums and finite angular terms included
};

template<class V> struct ww_current_terms {
    ww_vertex<V> fermion,charged,neutral,scalar,photon,partner;
    V shifts,loop;
};
struct ww_current_expression : ww_current_terms<amp_expression> {
    amp_expression born,exchange; // full tree and its neutrino term
};
ww_current_expression sew_ww_current(const model&,const std::string& beam,ww_spins);

struct ww_current_result : ww_current_terms<ct_value> {
    // Each aggregate loop coefficient is 2 B*V, summed over the W
    // spins and averaged over the lepton spins, with the complete B.
    long double born{};
    struct spin : ww_current_terms<ct_value> {long double born{},exchange{};};
    std::array<spin,36> amplitudes{};
    spin helicity(ww_spins) const;
};

class ww_current {
  public:
    ww_current(const model&,const std::string& beam,ew_inputs);
    ww_current_result evaluate(long double s,long double cosine) const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
} // namespace hepcat::sm_loop
