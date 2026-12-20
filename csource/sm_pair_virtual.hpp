#pragma once
#include "sm_pair_radiation.hpp"
#include <array>
#include <complex>

namespace hepcat::sm_loop {

// One additional virtual photon on the two open lines. The hard neutral
// exchange may be a photon, Z or Higgs. No closed vacuum insertion,
// purely weak loop, real weak boson, or strong correction is included.
struct pair_virtual_expression {
    amp_expression born,initial,final,interference,loop;
};
// Fixed twice-helicities in physical order. The loop pieces are amplitudes,
// before taking the spin sum. The third joins the two fermion lines.
pair_virtual_expression sew_pair_virtual(const model&,const std::string& beam,
                                         const std::string& field,std::array<int,4> helicity);

struct pair_virtual_result {
    struct spin {
        long double born{};
        struct correction {
            std::complex<long double> double_pole{},single_pole{},finite{};
        };
        correction initial,final,interference;
    };
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
    // Coefficients of 2 Re(B* V), summed over final spins and colors
    // and averaged over both incident spins. No flux factor.
    long double born{};
    integrated_photon initial{},final{},interference{},virt{};
};
struct pair_photonic_rate {
    long double born{},inclusive{}; // GeV^-2
    integrated_photon virt{},real{};
};
pair_virtual_result evaluate_pair_virtual(const two_mass_evaluator&,long double cosine,
                                          long double mu);
pair_photonic_rate integrate_photonic_pair(const two_mass_evaluator&,long double mu,
                                          unsigned order=32,long double min_pair_mass=0);
} // namespace hepcat::sm_loop
