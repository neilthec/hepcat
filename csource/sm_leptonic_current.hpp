#pragma once
#include "sm_pair_nlo.hpp"
#include <filesystem>
#include <memory>

namespace hepcat::sm_loop {

// Distinct doublets, physical order nu_i, anti-lepton_i, nu_j,
// anti-lepton_j. Use the model's charged particle names for i and j.
// Using both anti-names selects anti-neutrino and lepton on both sides.
// The scattering angle is that between the two neutral particles.
struct leptonic_current_expression {
    amp_expression born,loop;
};
leptonic_current_expression sew_leptonic_current(const model&,const std::string& initial,
                                               const std::string& final,std::array<int,4> h);

struct leptonic_current_result {
    struct spin {
        long double born{};
        ct_value loop{};
    };
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
    long double born{};
    ct_value virt{}; // 2 B*V averaged over the incoming charged spin
};

// Keep the elementary model alive. The spin projections use exact
// symbolic masses and are shared across evaluations of this object.
class leptonic_current {
  public:
    leptonic_current(const model&,const std::string& initial,const std::string& final,ew_inputs);
    leptonic_current_result evaluate(long double s,long double cosine) const;
    long double initial_mass() const;
    long double final_mass() const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};

void write_leptonic_current_spinas(const model&,const std::filesystem::path& output);
} // namespace hepcat::sm_loop
