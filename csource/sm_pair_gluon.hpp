#pragma once
#include "sm_pair_virtual.hpp"
#include "sm_open_line.hpp"
#include <filesystem>

namespace hepcat::sm_loop {

// One extra virtual gluon on a massive quark pair produced by a colorless
// lepton pair. Physical order l, anti-l, q, anti-q. Suppress the common
// color delta and overall i. Each input helicity is doubled.
struct pair_gluon_expression {
    amp_expression born,loop;
};
pair_gluon_expression sew_pair_gluon(const model&,const std::string& beam,
                                      const std::string& field,std::array<int,4> helicity);

// Replay one of the expressions with explicit alpha_s. Only the physical
// timelike annihilation region is covered, above both pair thresholds.
ct_value evaluate_pair_gluon_expression(const amp_expression&,const model&,ew_inputs,
                                         long double alpha_s,long double s,long double cosine);

struct pair_gluon_result {
    struct spin {
        long double born{};
        open_value loop{};
    };
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
    // Final colors and spins summed. Average only the physical beam spins.
    long double born{};
    integrated_photon virt{}; // coefficients of 2 Re(B*V)
};

// Bind the elementary couplings and scale once for repeated events.
class pair_gluon {
  public:
    pair_gluon(const model&,const std::string& beam,const std::string& field,
               ew_inputs,long double alpha_s);
    pair_gluon_result evaluate(long double s,long double cosine) const;
    long double beam_mass() const {return k.beam_mass;}
    long double mass() const {return k.m;}
  private:
    two_mass_parameters<long double> k;
    long double scale,factor;
    bool chiral;
};

pair_gluon_result evaluate_pair_gluon(const model&,const std::string& beam,
                                        const std::string& field,ew_inputs,long double alpha_s,
                                        long double s,long double cosine);

// All lepton and neutrino beams with a massive final quark, as a linked
// SPINAS client, plus signed symbolic Born and virtual helicities.
void write_pair_gluon_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
