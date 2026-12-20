#pragma once

#include "qed_loop.hpp"
#include "qed_loop_plan.hpp"
#include <memory>
#include <utility>

namespace hepcat::qed_loop {

// All momenta enter. The two spinors in a wave are the angle and square
// columns for an electron, or the two dual rows for a positron. Supply the
// crossing phases and any complex conjugations before calling the library.
using momentum = std::array<value,4>;   // energy, px, py, pz
using spinor = std::array<value,2>;
using wave_pair = std::array<spinor,2>;
struct external {
    leg type;
    momentum p;
    momentum polarization{};
    wave_pair wave{};
};

// On-shell convenience inputs. For a negative-helicity photon supply a
// square reference. For positive helicity supply an angle reference.
external electron_state(momentum p, real mass, unsigned spin, bool outgoing=false);
external helicity_photon(spinor angle, spinor square, int helicity, spinor reference);

struct quadrature_check {
    value amplitude;
    real change;
    unsigned order;
    bool converged; // agreement under refinement, not a certified bound
};

// Prepared at fixed external momenta and spin states. Coefficients of the
// spinor numerator polynomial are built once, before parameter integration.
class prepared_loop {
  public:
    std::size_t cycles() const;
    unsigned dimension() const;
    // The unit cube contains one coordinate per independent parameter of
    // the longest cycle. Shorter cycles ignore surplus coordinates.
    value sample(const std::vector<real>& cube, real deformation=0) const;
    // Fixed tensor-product Gauss order per variable. Check convergence
    // independently, especially near thresholds or for small photon masses.
    value evaluate(unsigned order, real deformation=0) const;
    quadrature_check refine(unsigned first, unsigned last, real abs_tol,
                            real rel_tol, real deformation=0) const;
  private:
    friend class one_loop;
    struct data;
    explicit prepared_loop(std::shared_ptr<const data> p) : data_(std::move(p)) {}
    std::shared_ptr<const data> data_;
};

// Process a single prepared cycle at a time without retaining a catalogue
// of numerator polynomials. The cycle reference is valid in the callback.
using cycle_visitor = std::function<void(const cycle&,const prepared_loop&)>;

struct sewn_terms;
class one_loop {
  public:
    const parameters& inputs() const { return p_; }
    one_loop(const model& cubic, const model& catalog, parameters p);
    void visit(const std::vector<external>& legs, const cycle_visitor& visitor) const;
    prepared_loop prepare(const std::vector<external>& legs) const;
    value evaluate(const std::vector<external>& legs, unsigned order,
                   real deformation=0) const;
    value sample(const std::vector<external>& legs,
                 const std::vector<real>& cube, real deformation=0) const;
  private:
    friend class loop_formula;
    friend prepared_loop integrate_formula(const one_loop&,const std::vector<external>&,
                                           const std::vector<sewn_terms>&);
    prepared_loop assemble(const std::vector<external>& legs,
                           const cycle_visitor& visitor,
                           const std::vector<sewn_terms>* formula=nullptr) const;
    parameters p_;
    two_point bubbles_;
    real field_; // on-shell electron field subtraction in units e^2/(16 pi^2)
};

} // namespace hepcat::qed_loop
