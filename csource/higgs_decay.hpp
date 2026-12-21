#pragma once

#include "model.hpp"
#include <complex>
#include <set>
#include <string>
#include <vector>

namespace hepcat::sm_loop {

// All masses and v in GeV. A vanishing fermion mass also sets its Yukawa
// coupling to zero. This permits matching different flavor schemes.
struct higgs_inputs {
    long double mh=125, mw=80.4L, mz=91.1876L, vev=246.22L;
    long double alpha=1/137.035999084L, alpha_s=.118L;
    long double mt=173, mb=4.2L, mc=1.3L, ms=.095L, mu=.00216L, md=.00470L;
    long double me=.0005L, mmu=.105L, mtau=1.777L;
    unsigned order=96;
};

struct higgs_cycles {
    std::set<std::string> fermions;
    bool vector=false;
};
higgs_cycles sew_higgs_cycles(const model&,const std::string& channel);

struct decay_result {
    using amplitude = std::complex<long double>;
    std::vector<std::pair<std::string,amplitude>> terms;
    amplitude form_factor{}, equal_helicity{}; // coefficient of delta^{ab} for gg
    long double squared{}; // all helicities and colors, no symmetry factor
    long double width{};   // includes identical-particle factor
};

decay_result higgs_decay(const model& sm, const higgs_inputs& input,
                         const std::string& channel);
} // namespace hepcat::sm_loop
