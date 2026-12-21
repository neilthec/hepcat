#pragma once
#include "sm_pair_virtual.hpp"
#include "sm_pair_weak.hpp"

namespace hepcat::sm_loop {

// Signed two-body amplitudes, at fixed physical helicities. The virtual
// sum contains the renormalized weak part (including closed fermions)
// and the photon correction on the open lines. No QCD or weak radiation.
// Use sew_two_mass_photon for the real square at three-body kinematics.
struct pair_nlo_expression {
    amp_expression born,photonic,weak,loop;
};
pair_nlo_expression sew_pair_nlo(const model&,const std::string& beam,
                                 const std::string& field,std::array<int,4> helicity);

// Evaluate the integral moments in a signed virtual amplitude. UV and
// infrared simple poles remain separate. All charged masses are positive.
ct_value evaluate_pair_nlo_expression(const amp_expression&,const model&,ew_inputs,
                                       long double s,long double cosine);
// Explicit strong coupling for a virtual coefficient with a gluon.
ct_value evaluate_pair_nlo_expression(const amp_expression&,const model&,ew_inputs,
                                       long double s,long double cosine,long double alpha_s);

struct pair_nlo_result {
    long double born{};
    pair_virtual_result photonic;
    weak_pair_result weak;
    integrated_photon virt{}; // 2 Re(B*V) with initial average and final sums
    struct spin {
        long double born{};
        pair_virtual_result::spin::correction loop{};
    };
    spin helicity(std::array<int,4>) const;
};

struct pair_nlo_rate {
    // GeV^-2. virt includes the photonic and weak contributions.
    long double born{},weak{},inclusive{};
    integrated_photon photonic{},virt{},real{};
};

pair_nlo_result evaluate_pair_nlo(const weak_pair&,long double s,long double cosine);

// The cut is on the invariant mass in GeV of the outgoing fermion pair,
// inclusive of unresolved photons. A cut of zero uses the physical threshold.
// Reject zero-width neutral poles in the accepted mass interval.
pair_nlo_rate integrate_pair_nlo(const weak_pair&,long double s,unsigned order=32,
                                 long double min_pair_mass=0);

} // namespace hepcat::sm_loop
