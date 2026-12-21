#pragma once

#include "sm_ew_current.hpp"

namespace hepcat::sm_loop {

// Two massless fermion ends joined by a neutral current of invariant s.
// Choose "Z" or "A.+". The latter labels the photon species. Both
// chiralities are returned, even when no photon tree is present.
// LoopS stays independent of every pole mass in the symbolic result.
neutral_formula sew_neutral_exchange(const model&,const std::string& field,
                                     const std::string& boson);

// Only .left and .right are populated. No phase space, spin average or
// real correction applies to one end of an exchange. Include the
// renormalized two-point insertion and remaining cycle products before
// checking UV finiteness. The timelike prescription uses s+i0.
neutral_result evaluate_neutral_exchange(const neutral_formula&,const model&,
                                         long double s,ew_inputs,
                                         const std::vector<std::string>& charge_at_mz={});

// For the charged current only .left and .double_coefficient apply.
// Use two particle names in the same order as sew_charged_current.
// The single IR pole is in .left.ir, including both fermion fields.
charged_formula sew_charged_exchange(const model&,const std::string& field,
                                     const std::string& partner,const std::string& boson);
charged_result evaluate_charged_exchange(const charged_formula&,const model&,
                                         long double s,ew_inputs);

inline neutral_result evaluate_neutral_exchange(const neutral_formula& f,const model& m,long double s) {
    return evaluate_neutral_exchange(f,m,s,model_ew_inputs(m));
}
inline charged_result evaluate_charged_exchange(const charged_formula& f,const model& m,long double s) {
    return evaluate_charged_exchange(f,m,s,model_ew_inputs(m));
}
} // namespace hepcat::sm_loop
