#pragma once

#include "sm_loop_formula.hpp"
#include "sm_loop_selectors.hpp"
#include <filesystem>

namespace hepcat {

struct loop_projection {
    std::string key;
    std::vector<std::string> incoming; // canonical all-incoming order of this formula
    // At four points, one string of possible states for each momentum.
    // Spins refer to the physical crossing (outgoing spins on legs 3 and 4).
    std::vector<std::string> spin_basis;
    std::string with_spin(const std::string& spin) const;
};

// A family of one-loop coefficients, not a sum of different spins or orders.
// Only the selected coefficient is materialized, so the caller controls memory.
class one_loop_amplitude {
  public:
    const std::vector<std::string>& particles() const { return particles_; }
    const std::vector<loop_projection>& projections() const { return projections_; }
    std::size_t products() const { return products_; }
    std::size_t proper_products() const { return proper_; }
    sm_loop::coefficient symbolic(std::size_t index = 0) const;
    sm_loop::coefficient symbolic(const std::string& key) const;
    sm_loop::coefficient symbolic(std::size_t index, const std::string& spin) const;

    // Separate files per projection, so independent spin and color
    // coefficients are never mistaken for a single expression.
    void write_formulas(const std::filesystem::path&) const;

    // Emit the full numerical client, plus matched host launchers wherever
    // a finite observable has been implemented. See integration.json.
    void write_spinas(const std::filesystem::path&) const;

  private:
    friend one_loop_amplitude construct_one_loop(const std::vector<std::string>&, const model&, loop_order);
    one_loop_amplitude(const std::vector<std::string>&, const model&, loop_order);
    loop_order order_;
    model model_;
    std::vector<std::string> particles_;
    std::vector<loop_projection> projections_;
    std::size_t products_ = 0, proper_ = 0;
};

// Elementary SM (model 1), two through four all-incoming particle labels.
// Use A and G for the massless vectors. The result states which spin,
// tensor and coupling projections are available, with their own leg order.
// initial_pair requires a two-body host with the first two incident species.
// An unavailable crossing throws before writing any project.
one_loop_amplitude construct_one_loop(const std::vector<std::string>&, const model&,
                                      loop_order = loop_order::canonical);

} // namespace hepcat
