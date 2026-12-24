#pragma once
#include "sm_pair_nlo.hpp"
#include <filesystem>
#include <memory>
#include <vector>

namespace hepcat::sm_loop {

// Physical order nu, anti-nu, f, anti-f. The charged partner of the
// incident neutrino and identical flavors require a second pairing and
// are excluded. Ordered masses and doubled helicities. Strip a common i
// and, for quarks, the single color delta. LoopS and LoopCosTheta specify
// the two-body point. Use evaluate_pair_nlo_expression for replay.
using neutral_pair_expression=pair_nlo_expression;
neutral_pair_expression sew_neutral_pair(const model&,const std::string& beam,
                                         const std::string& field,std::array<int,4> helicity);

// Physical order lepton,f,lepton,f. Names specify particles or
// antiparticles independently. Include charged exchange if the model
// couples the two lines. The gluon contribution is zero for leptons.
struct neutral_transfer_expression {
    amp_expression born,photonic,weak,loop,gluon;
};
neutral_transfer_expression sew_neutral_transfer(const model&,const std::string& beam,
    const std::string& field,std::array<int,4> helicity);

struct neutral_transfer_result {
    struct spin {
        long double born{};
        ct_value ew{},strong{};
    };
    // Four physical helicities in (--,-+,+-,++) order for the massive
    // particle, incident spin first. The neutrino has a single helicity.
    // For a massive beam use all 16 spins in lexicographic order.
    std::vector<spin> amplitudes;
    long double born{};
    ct_value ew{},strong{}; // spin and color averaged interferences
};

class neutral_transfer {
    struct data;
    std::shared_ptr<const data> p;
public:
    neutral_transfer(const model&,const std::string& beam,const std::string& field,
                     ew_inputs);
    neutral_transfer_result evaluate(long double s,long double cosine) const;
};

struct neutral_pair_result {
    struct spin {
        long double born{};
        ct_value weak{},photonic{},loop{};
    };
    std::array<spin,16> amplitudes{};
    spin helicity(std::array<int,4>) const;
    // One physical incident polarization. Sum final spins and colors.
    long double born{};
    ct_value virt{}; // 2 B*V before taking the real part, no flux
};

// Renormalized virtual electroweak correction, including the open-line
// photon. QCD and any real emission are separate.
class neutral_pair {
  public:
    neutral_pair(const model&,const std::string& beam,const std::string& field,ew_inputs);
    neutral_pair_result evaluate(long double s,long double cosine) const;
    long double mass() const {return final_mass;}
    long double beam_mass() const {return 0;}
  private:
    weak_pair weak;
    long double final_mass;
};

// Runtime-selectable linked process and the 27 inequivalent model-1
// channels, one orientation of each distinct neutrino pair.
void write_neutral_pair_spinas(const model&,const std::filesystem::path& output);
} // namespace hepcat::sm_loop
