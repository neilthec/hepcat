#pragma once
#include "sm_two_mass_photon.hpp"
#include "sm_counterterms.hpp"
#include <memory>

namespace hepcat::sm_loop {

// Closed fermion loops in neutral annihilation. Each coefficient includes
// its on-shell subtraction. The mixing coefficient multiplies the sum
// of the two ordered photon-Z currents divided by s-MZ^2.
template<class T> struct closed_pair_factors {
    T photon,mixing,weak,longitudinal,higgs;
};
struct closed_pair_expression {
    amp_expression born,photon,mixing,weak,longitudinal,higgs,loop;
};
closed_pair_expression sew_pair_closed(const model&,const std::string& beam,
                                       const std::string& field,std::array<int,4> helicity);

struct closed_pair_result {
    // Spin-averaged Born square and 2 Re(B*V), including final colors.
    long double born{};
    ct_value photon,mixing,weak,longitudinal,higgs,loop;
    struct spin {
        long double born{};
        ct_value photon,mixing,weak,longitudinal,higgs,loop;
    };
    std::array<spin,16> amplitudes{};
    // Signed amplitudes before interference in the physical particle order.
    spin helicity(std::array<int,4>) const;
};

class closed_pair {
  public:
    closed_pair(const model&,const std::string& beam,const std::string& field,ew_inputs);
    closed_pair_factors<ct_value> factors(long double s) const;
    closed_pair_result evaluate(long double s,long double cosine) const;
    long double born_rate(long double s) const;
    // Just the closed-fermion correction, with flux and phase space, in GeV^-2.
    long double integrate(long double s) const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
} // namespace hepcat::sm_loop
