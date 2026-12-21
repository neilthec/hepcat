#pragma once

#include "sm_ew.hpp"
#include <map>
#include <string>
#include <vector>

namespace hepcat::sm_loop {

// Electroweak = photon + weak. Weak includes W, Z and Higgs.
enum class fermion_sector { full, electroweak, qed, weak, qcd };

// The inverse two-point product has momentum coefficients 1-left and
// 1-right and like-end coefficient -m-scalar. The latter has mass dimension
// one. No right-handed external neutrino is introduced by this convention.
struct fermion_self_energy {
    ew_function left, right, scalar;
    // For a scaleless massless gauge correction at s=0, the value is
    // retained as UV minus IR. Its momentum derivative has no finite limit.
    bool slope_defined = true;
};

struct fermion_constants {
    ew_term mass;        // additive mass counterterm, m_bare = m + mass
    ew_term left, right; // field counterterms, use one half per external end
};

class fermion_loop {
  public:
    explicit fermion_loop(const model& m):fermion_loop(m,model_ew_inputs(m),model_alpha_s(m)) {}
    fermion_loop(const model& m,ew_inputs in):fermion_loop(m,in,model_alpha_s(m)) {}
    fermion_loop(const model&,ew_inputs,long double alpha_s);
    // Use model particle names, e.g. "t", "e" or "ne". Real pole masses,
    // diagonal quark mixing, real on-shell subtractions, as for electroweak.
    fermion_self_energy self_energy(const std::string& field, long double s,
                                   fermion_sector = fermion_sector::full) const;
    fermion_constants on_shell(const std::string& field,
                               fermion_sector = fermion_sector::full) const;
    fermion_self_energy renormalized(const std::string& field, long double s,
                                    fermion_sector = fermion_sector::full) const;

  private:
    struct product {
        fermion_sector sector;
        bool higgs;
        long double m, b;         // internal fermion mass and boson mass squared
        long double ll, rr, lr;   // products of couplings including 1/(16 pi^2)
    };
    struct species {
        long double mass;
        std::vector<product> terms;
    };
    long double mu2;
    std::map<std::string,species> fields;
    const species& get(const std::string& field) const;
};

} // namespace hepcat::sm_loop
