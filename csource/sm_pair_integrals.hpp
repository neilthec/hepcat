#pragma once
#include <array>
#include <complex>
#include <vector>

namespace hepcat::sm_loop {

// The common (4 pi)^epsilon / Gamma(1-epsilon) is removed. The UV
// single pole is separate from the infrared double and single poles.
struct pair_laurent {
    std::complex<long double> uv{}, double_pole{}, ir{}, finite{};
};

// For d_i=(k+p_i)^2-m_i^2 with p_0=0, the coefficients multiply
// 1, p_i, the metric and p_i p_j. Array index 0 denotes p_1.
// Both entries of an off-diagonal pair are stored. Sum over all
// i,j without an extra factor of two. Unused entries stay zero.
struct pair_tensor {
    pair_laurent scalar, metric;
    std::array<pair_laurent,3> vector;
    std::array<std::array<pair_laurent,3>,3> tensor;
    // Optional cubic triangle. C_001, C_002 multiply the three
    // permutations of the metric with a shift. C_111 through C_222
    // are indexed by the number of occurrences of the second shift.
    std::array<pair_laurent,2> metric_vector;
    std::array<pair_laurent,4> cubic;
};

// s_ij=(p_i-p_j)^2. Supply {s01}, {s01,s12,s20} or
// {s01,s12,s23,s30,s02,s13}, with two, three or four squared
// masses in cyclic order. mu is the common, unsquared UV and IR scale.
// No couplings, 1/(16 pi^2) or external spinors are included.
// For two massive opposite links with their adjacent fermions on the
// matching external mass shells and a spacelike other diagonal, the
// absorptive moments above threshold come directly from the two-body cut.
pair_tensor pair_integrals(const std::vector<long double>& invariants,
                           const std::vector<long double>& squared_masses,
                           long double mu,bool cubic_triangle=false);

// A symmetric coefficient. Index 0 counts metric pairs, indices
// 1 to 3 count the respective chords. Ranks up to eight are supported.
using pair_indices=std::array<unsigned,4>;
struct pair_moments {
    unsigned legs{},rank{};
    std::vector<pair_laurent> values;
    const pair_laurent& at(pair_indices) const;
};
pair_moments tensor_moments(const std::vector<long double>& invariants,
                            const std::vector<long double>& squared_masses,
                            long double mu,unsigned rank);
} // namespace hepcat::sm_loop
