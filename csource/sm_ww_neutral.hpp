#pragma once
#include "sm_ww_current.hpp"

namespace hepcat::sm_loop {

// Incoming neutral end of lepton annihilation into W pairs. The two
// weak vertex families are named by the pair meeting the neutral end.
// The virtual photon on the lepton line is kept separately. Projected
// entries are diagnostics, never added to the corresponding full terms.
template<class V> struct ww_neutral_terms {
    ww_vertex<V> fermion,boson,photon;
    V bosonic; // neutral insertions, bosonic input shifts and W residues
    V external; // incident residues and charged mass shift
    V loop; // partial virtual amplitude, with UV and soft poles
};
struct ww_neutral_expression : ww_neutral_terms<amp_expression> {
    amp_expression born,exchange; // all tree terms, neutral terms only
};
ww_neutral_expression sew_ww_neutral(const model&,const std::string& beam,ww_spins);

struct ww_neutral_result : ww_neutral_terms<ct_value> {
    // Spin sum with the two incident spins averaged. Each virtual
    // coefficient is the complex interference with the entire tree.
    long double born{};
    struct spin : ww_neutral_terms<ct_value> {long double born{},exchange{};};
    std::array<spin,36> amplitudes{};
    spin helicity(ww_spins) const;
};
class ww_neutral {
  public:
    ww_neutral(const model&,const std::string& beam,ew_inputs);
    ww_neutral_result evaluate(long double s,long double cosine) const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
} // namespace hepcat::sm_loop
