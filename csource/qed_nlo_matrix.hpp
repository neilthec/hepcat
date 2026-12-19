#pragma once

#include <array>
#include <complex>
#include <string>
#include <vector>

namespace hepcat::qed_nlo {

// Physical momenta (E, px, py, pz) in units of m. Incoming beams appear
// first. Append 'a' to the Born labels for real emission. e, E and a
// denote the electron, positron and photon, respectively.
inline constexpr unsigned max_born_legs = 7;
inline constexpr unsigned max_real_legs = max_born_legs + 1;
using event = std::array<std::array<double,4>,max_real_legs>;

// Complex closed charged cycle with unit vector couplings, including
// the loop measure. Four or six neutral massless external states.
// Four states also admit massless internal fermions and a single massive
// external vector with zero-based slot massive and mass mz.
std::vector<std::complex<double>> vector_cycle(const event& p, unsigned n,
                                               double mass, bool alternate=false,
                                               int massive=-1, double mz=0);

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
    // Physical helicity weights without averaging. Lexicographic order
    // (- before +), first leg most significant. Divide their sum by four.
    std::vector<weight> helicities(const std::string& legs, const event& p) const;
    double real(const std::string& legs, const event& p) const;
    double born(const std::string& legs, const event& p) const;

    // One orthonormal spin state per external leg, bit i for leg i.
    // The uniform sampling weight includes 2^n. Use the same mask on
    // both reduced and radiating kinematics for soft subtraction.
    weight sample(const std::string& legs, const event& p, unsigned spin_mask) const;
    double sample_tree(const std::string& legs, const event& p, unsigned spin_mask) const;

  private:
    friend class integrand;
    enum class reduction { standard, alternate, translated };
    weight evaluate_spins(const std::string&, const event&, int spin_mask,
                          std::vector<weight>* helicity_weights=nullptr,
                          reduction method=reduction::standard) const;
    double e2_;
};

} // namespace hepcat::qed_nlo
