#pragma once
#include "sm_charged_boson.hpp"
#include "sm_neutral_elastic_point.hpp"
#include <memory>

namespace hepcat::sm_loop {
// The external charges change the soft pole, not the spin projections.
using charged_boson_point = neutral_elastic_point;
charged_boson_point evaluate_charged_boson(const model&,const std::string& key,
                                          long double energy,long double cosine,const ew_inputs&);

// Prepare a single channel once for an angular survey. The elementary
// model must outlive the kernel. Event-dependent moments never cross
// a change in energy or angle.
class charged_boson_kernel {
    struct state;
    std::shared_ptr<const state> p;
public:
    charged_boson_kernel(const model&,const std::string& key,const ew_inputs&);
    charged_boson_point evaluate(long double energy,long double cosine,unsigned workers=1) const;
};

// Momentum replacement on a photon leg. Report the real mass prescription
// and the effect of continuing the internal mass to its complex pole.
struct photon_replacement {
    std::complex<long double> born,ir,finite,continued;
};
photon_replacement test_photon_replacement(const model&,const std::string& key,
    const std::string& spin,long double energy,long double cosine,const ew_inputs&);
} // namespace hepcat::sm_loop
