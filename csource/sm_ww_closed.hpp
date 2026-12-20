#pragma once

#include "sm_counterterms.hpp"
#include "sm_ew.hpp"
#include <array>
#include <memory>

namespace hepcat::sm_loop {

// Incoming lepton, antilepton, outgoing W-, W+. Entries are twice
// the physical helicity. Stable W bosons, positive charged masses,
// diagonal mixing. Only the sector with a closed fermion loop.
using ww_spins=std::array<int,4>;

struct closed_ww_expression {
    amp_expression born;
    amp_expression shifts;    // two-point products and on-shell variations
    amp_expression triangles; // proper three-point products
    amp_expression loop;      // sum, without the Born amplitude
};
closed_ww_expression sew_ww_closed(const model&,const std::string& beam,ww_spins);
ct_value evaluate_ww_expression(const amp_expression&,const model&,ew_inputs,
                                long double s,long double cosine);

struct closed_ww_result {
    struct spin {
        long double born{};
        ct_value shifts,triangles,loop;
    };
    std::array<spin,36> amplitudes{};
    spin helicity(ww_spins) const;
    // The corresponding incident spin averages, summed over W spins.
    // The loop members hold 2 B*V. Take the real part for the rate.
    long double born{};
    ct_value shifts,triangles,loop;
};

// Integrated Born and closed-fermion interference in GeV^-2.
struct closed_ww_rate {
    long double born{},interference{};
};

class closed_ww {
  public:
    closed_ww(const model&,const std::string& beam,ew_inputs);
    closed_ww_result evaluate(long double s,long double cosine) const;
    closed_ww_rate integrate(long double s,unsigned order=32) const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};
} // namespace hepcat::sm_loop
