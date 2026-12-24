#pragma once
#include "sm_pair_nlo.hpp"
#include <filesystem>
#include <memory>

namespace hepcat::sm_loop {

// Physical order nu_i, anti-lepton_i, up_j, anti-down_j. Use the names
// of the charged lepton and the up quark, e.g. ("e","u"). Their two
// conjugate names ("E","U") request the charge-conjugate process.
// Reverse the order of the two names for quark beams. The first
// leg on either side is the neutrino or the up quark (or antiparticle).
// Coefficients are for one matching color, in the scattering plane.
struct semileptonic_current_expression {
    amp_expression born,ew,qcd,loop;
};
semileptonic_current_expression sew_semileptonic_current(const model&,const std::string& beam,
                                                       const std::string& up,std::array<int,4> h);

struct semileptonic_current_result {
    struct spin {
        long double born{};
        ct_value ew{},qcd{};
    };
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
    long double born{};
    ct_value ew{},qcd{}; // 2 B*V with incident spin and color averages
};

class semileptonic_current {
  public:
    semileptonic_current(const model&,const std::string& beam,const std::string& up,ew_inputs);
    semileptonic_current(const model&,const std::string& beam,const std::string& up,
                         ew_inputs,long double alpha_s);
    semileptonic_current_result evaluate(long double s,long double cosine) const;
    long double lepton_mass() const;
    long double up_mass() const;
    long double down_mass() const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
void write_semileptonic_current_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
