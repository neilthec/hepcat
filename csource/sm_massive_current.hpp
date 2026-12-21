#pragma once
#include "sm_massive_photon.hpp"
#include <optional>

namespace hepcat::sm_loop {

// Two independent spinor ends per chirality. The second coefficient
// multiplies (p,a) with p the incoming fermion and a the polarization.
// A Higgs has only the first end. The neutral electromagnetic correction
// is kept separate, including the two external field subtractions.
struct massive_end {
    amp_expression tree,vertex,momentum,counterterm;
    // In a charged transfer the other end need not be conserved. Keep
    // the coefficient of (p-q,a) independently of that of (p,a).
    std::optional<amp_expression> displacement;
};
struct massive_current_formula {
    std::string field,partner,boson;
    massive_end left,right;
    std::optional<massive_photon_formula> photon;
    unsigned fermion_insertions, boson_insertions;
    bool exchange=false;
};
massive_current_formula sew_massive_current(const model&,const std::string& field,
                                             const std::string& boson);
massive_current_formula sew_massive_current(const model&,const std::string& field,
                                             const std::string& partner,const std::string& boson);

// On-shell spin coefficients and summed interference, including the
// radiation of a photon. No QCD corrections. Cross the heavier second
// fermion to the initial state if it can decay to the other two legs.
struct massive_current_result {
    struct end { ct_value primary,momentum; };
    // Parent rest frame, first daughter along +z. Each allowed final
    // helicity pair selects one parent spin. The common phase of each
    // row is arbitrary. Interfere the loop with the tree in that row.
    struct spin {
        int first,second; // twice fermion helicity, vector helicity unchanged
        ct_value amplitude;
        long double weight; // color sum and initial average
    };
    end left,right;
    std::vector<spin> helicities;
    bool crossed;
    long double born,double_pole,single_pole,finite;
    integrated_photon real;
    long double born_width,inclusive_width;
};

struct massive_current_options {
    std::vector<std::string> charge_at_mz; // additional massive fields, e.g. {"b"}
    long double cutoff_fraction=1;
    // Skip the real-emission integral. Both widths and real stay zero.
    bool virtual_only=false;
};
massive_current_result evaluate_massive_current(const massive_current_formula&,const model&,
                                               ew_inputs,massive_current_options={});

namespace massive_current_detail {
// Invariant coefficients before choosing a physical decay or a
// subthreshold spin projection. Both use the same Laurent series.
struct pair_ends {
    long double m,M;
    massive_current_result::end left,right;
};
pair_ends evaluate_pair_ends(const massive_current_formula&,const model&,
                             long double s,ew_inputs,massive_current_options,bool closed);
} // namespace massive_current_detail

// Transverse neutral exchange. Supply Z or A.+ and the squared invariant
// independently of the physical internal masses. Return the on-shell
// fermion pair coupled to a conserved current, including its diagonal
// photon correction. No propagator, other current or phase-space factor
// is included. The parent spin average is a projection, not a width.
massive_current_formula sew_massive_exchange(const model&,const std::string& field,
                                              const std::string& boson);
massive_current_result evaluate_massive_exchange(const massive_current_formula&,const model&,
                                                long double s,ew_inputs,massive_current_options={});
inline massive_current_result evaluate_massive_current(const massive_current_formula& f,const model& m) {
    return evaluate_massive_current(f,m,model_ew_inputs(m));
}
inline massive_current_result evaluate_massive_exchange(const massive_current_formula& f,const model& m,long double s) {
    return evaluate_massive_exchange(f,m,s,model_ew_inputs(m));
}
} // namespace hepcat::sm_loop
