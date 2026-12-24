#pragma once
#include "sm_ew.hpp"
#include "amp_expression.hpp"
#include <array>
#include <complex>
#include <filesystem>
#include <memory>

namespace hepcat::sm_loop {
// Incoming gluons along +z and -z. The two reduced amplitudes multiply
// (e1.e2) h3 and (e1x e2y - e1y e2x) respectively, per color delta.
// Both require h3=h4. Axes x and y refer to the same lab basis.
struct gluon_lepton_result {
    std::complex<long double> scalar{}, axial{};
    std::complex<long double> helicity(std::array<int,4>) const;
    long double averaged() const;
};
class gluon_leptons {
    struct data;
    std::shared_ptr<const data> d;
public:
    gluon_leptons(const model&,const std::string& lepton);
    amp_expression amplitude(std::array<int,4>) const; // doubled physical helicities
    // Unpolarized elastic gluon plus lepton or antilepton. LoopT is the
    // signed momentum transfer between the gluons, t <= 0.
    amp_expression elastic_squared_formula() const;
    long double elastic_squared(long double t) const;
    gluon_lepton_result evaluate(long double energy,unsigned order=96) const;
    gluon_lepton_result evaluate(long double energy,const ew_inputs&,long double alpha_s,
                                 unsigned order=96) const;
};
void write_gluon_lepton_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
