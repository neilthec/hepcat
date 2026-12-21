#pragma once
#include "amp_expression.hpp"
#include "higgs_decay.hpp"
#include <filesystem>
#include <memory>

namespace hepcat::sm_loop {

// Loop-induced h -> V A and h -> G G. Order the massive leg first.
// Both the symbolic amplitude and the integrated coefficient use the
// same reduced parameter moments. No tree amplitude enters the result.
class radiative_higgs {
    struct data;
    std::shared_ptr<const data> d;
public:
    radiative_higgs(const model&,const std::string& channel);
    amp_expression coefficient() const; // per color delta, GeV^-1
    amp_expression amplitude(int first,int second) const; // doubled outgoing helicities
    decay_result evaluate(unsigned order=96) const;
};
higgs_inputs model_higgs_inputs(const model&);
void write_radiative_higgs_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
