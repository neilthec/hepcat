#pragma once
#include "sm_neutral_pair.hpp"

namespace hepcat::sm_loop {

// Two coherent pairings in a neutrino-initiated reaction. Exchange
// contributions already include the sign for interchanging fermions.
// Physical order nu, anti-nu, f, anti-f. The loop is the full virtual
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
    ct_value virt{}; // 2 B*V summed over physical final spins
};

// Construct the exact coefficients once and replay their moments at
// arbitrary physical angles. The elementary model must outlive this object.
class exchange_pair {
  public:
    exchange_pair(const model&,const std::string& beam,const std::string& field,ew_inputs);
    exchange_pair_result evaluate(long double s,long double cosine) const;
    long double mass() const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
void write_exchange_pair_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
