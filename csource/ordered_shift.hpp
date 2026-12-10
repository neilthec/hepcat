#pragma once

#include "validation_precision.hpp"

namespace hepcat {
class amplitude;

// (p^0+p^3,p^1-i p^2,p^1+i p^2,p^0-p^3), in all-incoming conventions.
// Angles and squares are the two spinor endpoints with the SAME upper
// little-group polarization on each leg. For a scalar supply any nonzero
// coherent spinor pair for that momentum; it determines only the deformation.
// color_seed selects the same external SU(3) assignment as validation::point.
struct transverse_spin_point {
    std::vector<std::array<validation::complex, 4>> momenta;
    std::vector<validation::spinor> angles, squares;
    std::uint64_t reference_seed = 0, color_seed = 0;
};

// All-line transverse recursion for fully massive amplitudes with spin at most one.
// The caller must establish that the amplitude has zero boundary for this
// deformation. An additive local interaction cannot be recovered from cuts.
// Construction freezes the signed lower amplitudes and the numerical couplings
// and retains no reference to the process. Const evaluations are thread-safe.
// A singular auxiliary direction throws residue_singular for caller replay.
class ordered_shift_evaluator {
    struct program;
    std::shared_ptr<const program> compiled_;

public:
    explicit ordered_shift_evaluator(amplitude &, const validation::parameters &overrides = {},
                                     std::size_t workers = 1);
    std::size_t channels() const;
    validation::complex operator()(const validation::point &, std::uint64_t direction_seed) const;
    validation::complex operator()(const transverse_spin_point &, std::uint64_t direction_seed) const;
};

// Recompute the same recursion entirely at 160-bit precision. Reconstruct
// the phase point with masses() so derived model parameters and external
// momenta share the same precision. Supply one coherent (a,b) per leg.
class precise_ordered_shift_evaluator {
    struct program;
    std::shared_ptr<const program> compiled_;

public:
    explicit precise_ordered_shift_evaluator(amplitude &, const validation::parameters &overrides = {},
                                             std::size_t workers = 1);
    const std::vector<validation::precision::scalar> &masses() const;
    // Evaluate the coherent spinors already supplied by the reconstructed phase point.
    validation::precision::number operator()(const validation::precision::phase_point&,
                                             std::uint64_t direction_seed) const;
    validation::precision::number
    operator()(const validation::precision::phase_point &,
               const std::vector<validation::precision::vector> &little_group_coefficients,
               std::uint64_t direction_seed) const;
};
} // namespace hepcat
