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

// A closed spinor cycle with two, three or four internal momentum
// scales needs a mass on every link. The masks are indexed by external
// leg. A marked charged-current pair takes one member of a doublet to
// the other, with the partner mass following the marked transition.
struct cycle_ports {
    unsigned massive=0, axial=0, scalar=0, left=0, change=0;
    double external_mass=0, partner_mass=0;
};

// Check a four-particle physical event with two equal-mass particles.
// The other two are massless. This also applies if the coupling vanishes.
void check_pair_event(const event& p,unsigned massive,double mass);

// Unit couplings including the loop measure. Four or six external
// particles. A pair of scalar or chiral insertions is supported at
// four points. Products at a scalar exchange use the same phases.
std::vector<std::complex<double>> vector_cycle(const event& p, unsigned n,
    double mass, bool alternate=false, cycle_ports ports={},
    std::vector<std::complex<double>>* scalar_products=nullptr);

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
