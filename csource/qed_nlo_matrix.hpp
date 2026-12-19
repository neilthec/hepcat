#pragma once

#include <array>
#include <string>

namespace hepcat::qed_nlo {

// Physical momenta (E, px, py, pz) in units of m. Incoming beams appear
// first. Append 'a' to the Born labels for real emission. e, E and a
// denote the electron, positron and photon, respectively.
using event = std::array<std::array<double,4>,7>;

// All weights sum final spins and average initial spins (/4). Flux, phase
// space, cuts and identical-particle factors belong to the integrator.
// finite and pole are the finite and single-IR-pole parts of 2 Re(T* L)
// in the on-shell scheme at mu=m. For even photon-only processes the leading term is
// the finite spin average of |L|^2. The double pole is zero throughout.
struct weight { double born, finite, pole; };

class matrix {
  public:
    explicit matrix(const std::string& models_path, double alpha=1./137.035999084);
    weight evaluate(const std::string& legs, const event& p) const;
    double real(const std::string& legs, const event& p) const;
    double born(const std::string& legs, const event& p) const;

    // One orthonormal spin state per external leg, bit i for leg i.
    // The uniform sampling weight includes 2^n. Use the same mask on
    // both reduced and radiating kinematics for soft subtraction.
    weight sample(const std::string& legs, const event& p, unsigned spin_mask) const;
    double sample_tree(const std::string& legs, const event& p, unsigned spin_mask) const;

  private:
    weight evaluate_spins(const std::string&, const event&, int spin_mask) const;
    double e2_;
};

} // namespace hepcat::qed_nlo
