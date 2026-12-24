#pragma once
#include "sm_neutral_pair.hpp"

namespace hepcat::sm_loop {

// Coherent pairings when one pair is a neutrino pair. Exchange
// contributions already include the sign for interchanging fermions.
// The incident pair comes first. A charged lepton pair may precede
// the neutrino pair in a reversed reaction. The loop is the full virtual
// electroweak amplitude in the same convention as sew_neutral_pair.
struct exchange_pair_expression {
    amp_expression direct_born,exchange_born,born,direct,exchange,loop;
};
exchange_pair_expression sew_exchange_pair(const model&,const std::string& beam,
                                           const std::string& field,std::array<int,4> h);

struct exchange_pair_result {
    struct spin {
        long double born{};
        ct_value loop{};
    };
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
    long double born{};
    ct_value virt{}; // 2 B*V summed over final spins, averaged over beams
};

// Construct the exact coefficients once and replay their moments at
// arbitrary physical angles. The elementary model must outlive this object.
class exchange_pair {
  public:
    exchange_pair(const model&,const std::string& beam,const std::string& field,ew_inputs);
    exchange_pair_result evaluate(long double s,long double cosine) const;
    long double mass() const;
    long double beam_mass() const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
// Massless chiral elastic scattering in the physical spacelike region.
// Use particle names for both flavors. like=true selects two neutrinos
// or two antineutrinos. For a repeated flavor of opposite sign use
// exchange_pair, which includes the annihilation channel. No final
// identical-state divisor is included in an amplitude.
exchange_pair_expression sew_neutrino_scattering(const model&,const std::string& beam,
                                                 const std::string& field,bool like);
class neutrino_scattering {
  public:
    neutrino_scattering(const model&,const std::string& beam,const std::string& field,
                        bool like,ew_inputs);
    exchange_pair_result::spin evaluate(long double s,long double cosine) const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
void write_exchange_pair_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
