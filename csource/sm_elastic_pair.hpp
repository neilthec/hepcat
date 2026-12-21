#pragma once
#include "sm_pair_exchange.hpp"

namespace hepcat::sm_loop {

// Massive same-flavor charged-lepton scattering. Incoming particle,
// antiparticle, outgoing particle, antiparticle. Twice helicities.
// The exchange pieces include the Fermi sign. All terms are coherent.
exchange_pair_expression sew_elastic_pair(const model&,const std::string& field,std::array<int,4> h);

struct elastic_pair_result {
    using spin=exchange_pair_result::spin;
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
    long double born{};
    ct_value virt{}; // 2 B*V, initial spin average and final spin sum
};

// The elementary model must outlive this object. Construct all sixteen
// helicity coefficients once, then evaluate at physical s and cosine.
class elastic_pair {
  public:
    elastic_pair(const model&,const std::string& field,ew_inputs);
    elastic_pair_result evaluate(long double s,long double cosine) const;
    long double mass() const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};

void write_elastic_pair_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
