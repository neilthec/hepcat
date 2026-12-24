#pragma once
#include "sm_pair_nlo.hpp"
#include <filesystem>
#include <memory>

namespace hepcat::sm_loop {

// Coefficients of delta_21 delta_34 and T^a_21 T^a_34 respectively.
// These tensors are orthogonal for annihilation, with norms 9 and 2.
// Couplings are included throughout.
template<class T> struct quark_color {
    T singlet,octet;
};
template<class Born,class Virtual> struct quark_pair_terms {
    quark_color<Born> electroweak,strong;
    quark_color<Virtual> ew,mixed,qcd;
};
using quark_pair_expression=quark_pair_terms<amp_expression,amp_expression>;
// Neutral pairs use f fbar -> q qbar with either member of a
// doublet incident. For charged pairs give both particle labels,
// either both upper members or both lower members. The model
// determines the corresponding antiparticle labels.
// For elastic transfer use the physical particle or antiparticle
// names. The two color tensors follow the lines (13) and (24).
// Weak transfer uses the same two tensors for distinct doublets.
// A lepton endpoint removes the octet and its color multiplicity.
enum class quark_channel { neutral, charged, transfer, weak_transfer };
quark_pair_expression sew_quark_pair(const model&,const std::string& beam,
                                     const std::string& field,std::array<int,4> helicities,
                                     quark_channel=quark_channel::neutral);

using quark_pair_spin=quark_pair_terms<long double,ct_value>;
struct quark_pair_rates {
    // e^4, e^2 g_s^2, g_s^4 and e^6, e^4 g_s^2, e^2 g_s^4, g_s^6.
    std::array<long double,3> born{};
    std::array<ct_value,4> virt{};
    long double tree() const {return born[0]+born[1]+born[2];}
    ct_value correction() const {return virt[0]+virt[1]+virt[2]+virt[3];}
};
struct quark_pair_result {
    std::array<quark_pair_spin,16> amplitudes{};
    quark_pair_spin helicity(std::array<int,4>) const;
    quark_pair_rates summed(std::array<int,4>) const; // all colors, fixed spin
    unsigned singlet_norm=9; // product of the two color dimensions
    quark_pair_rates average{}; // initial spin and color average
};

// The elementary model must outlive the process. The default g_s
// follows the supplied model, with all its triplet masses active.
class quark_pair {
  public:
    quark_pair(const model&,const std::string& beam,const std::string& field,ew_inputs,
               quark_channel=quark_channel::neutral);
    quark_pair(const model&,const std::string& beam,const std::string& field,ew_inputs,long double alpha_s,
               quark_channel=quark_channel::neutral);
    quark_pair_result evaluate(long double s,long double cosine) const;
    quark_pair_result evaluate(long double s,long double cosine,long double scale) const;
    std::array<long double,4> masses() const;
  private:
    struct data;
    std::shared_ptr<const data> p;
};

void write_quark_pair_spinas(const model&,const std::filesystem::path& output,
                              const std::string& beam,const std::string& field,
                              quark_channel=quark_channel::neutral);
} // namespace hepcat::sm_loop
