// HEPCAT, Copyright (C) 2026 Neil Christensen. GPL-3.0-or-later.
#pragma once
#include "spinas-runtime.hpp"
#include <algorithm>
#include <limits>
#include <vector>

namespace hepcat_spinas {

// Avoid a scaled hypot call for every tensor multiply in the normal
// range. Preserve hypot's protection against overflow and underflow.
inline ldouble magnitude(const cdouble& z) {
    const auto r2 = std::norm(z);
    if (r2 >= std::numeric_limits<ldouble>::min() && r2 <= std::numeric_limits<ldouble>::max())
        return std::sqrt(r2);
    return std::abs(z);
}

// First-order forward-error estimate, in units of machine epsilon. This
// measures cancellation in the expression from its cached kinematic factors.
struct conditioned_complex {
    cdouble value{};
    ldouble error = 0;
    conditioned_complex() = default;
    conditioned_complex(ldouble x) : value(x) {}
    conditioned_complex(cdouble z) : value(z), error(std::abs(z)) {}
    conditioned_complex(cdouble z, ldouble e) : value(z), error(e) {}
};
// The vectorized spin sums need an upper estimate, not the exact norm
// after each arithmetic operation. |Re z| + |Im z| bounds |z| from above.
// Apply it only inside a large tensor. Keep the ordinary norm in the
// final error test, in divisions, and in the polarized evaluator.
inline ldouble projection_bound(const cdouble& z) {
    return std::abs(z.real()) + std::abs(z.imag());
}
inline conditioned_complex projection_input(const cdouble& z) {
    return {z, projection_bound(z)};
}
inline void projection_add(conditioned_complex& a, const conditioned_complex& b) {
    a.value += b.value;
    a.error += b.error + projection_bound(a.value);
}
inline conditioned_complex projection_product(const conditioned_complex& a,
                                              const conditioned_complex& b) {
    const auto& x = a.value;
    const auto& y = b.value;
    const cdouble z{x.real()*y.real()-x.imag()*y.imag(), x.real()*y.imag()+x.imag()*y.real()};
    return {z, projection_bound(x)*b.error + projection_bound(y)*a.error + projection_bound(z)};
}
inline conditioned_complex operator+(conditioned_complex a, conditioned_complex b) {
    const auto z = a.value + b.value;
    return {z, a.error + b.error + magnitude(z)};
}
inline conditioned_complex& operator+=(conditioned_complex& a, conditioned_complex b) { return a = a+b; }
inline conditioned_complex operator-(conditioned_complex a) { return {-a.value, a.error}; }
inline conditioned_complex operator*(conditioned_complex a, conditioned_complex b) {
    const auto z = a.value * b.value;
    return {z, magnitude(a.value)*b.error + magnitude(b.value)*a.error + magnitude(z)};
}
inline conditioned_complex operator/(conditioned_complex a, conditioned_complex b) {
    const auto z = a.value / b.value;
    return {z, (a.error + std::abs(z)*b.error) / std::abs(b.value) + std::abs(z)};
}
inline cdouble power(cdouble a, cdouble b) { return std::pow(a,b); }
inline cdouble power(cdouble a, ldouble b) { return std::pow(a,b); }
inline conditioned_complex power(conditioned_complex a, conditioned_complex b) {
    const auto z = std::pow(a.value,b.value);
    if (a.value == cdouble{}) return {z, a.error == 0 ? 0 : std::numeric_limits<ldouble>::infinity()};
    return {z, std::abs(z)*(1+std::abs(b.value)*a.error/std::abs(a.value)+std::abs(std::log(a.value))*b.error)};
}
inline cdouble root(cdouble x) { return std::sqrt(x); }
inline conditioned_complex root(conditioned_complex x) {
    const auto z = std::sqrt(x.value);
    return {z, std::abs(z) + (x.error == 0 ? 0 : x.error/(2*std::abs(z)))};
}
inline ldouble relative_condition(conditioned_complex a) {
    if (!finite_complex(a.value) || !std::isfinite(a.error)) return std::numeric_limits<ldouble>::infinity();
    if (a.error == 0) return 0;
    return a.error / std::abs(a.value);
}

// Try a bounded set of permutations that preserve species, external role and
// available helicities. The input always remains a single physical point.
template<std::size_t N> std::vector<std::array<std::size_t,N>> bose_permutations(
        const std::vector<std::vector<std::size_t>>& groups) {
    using permutation = std::array<std::size_t,N>;
    permutation identity{};
    for (std::size_t i=0;i<N;++i) identity[i]=i;
    std::vector<permutation> result{identity};
    constexpr std::size_t limit = 24;
    // Try all single transpositions first, including legs late in a large group.
    for (const auto& group : groups)
        for (std::size_t distance=1;distance<group.size();++distance)
            for (std::size_t i=0;i+distance<group.size() && result.size()<limit;++i) {
                auto p=identity;
                std::swap(p[group[i]],p[group[i+distance]]);
                result.push_back(p);
            }
    for (std::size_t row=1;row<result.size() && result.size()<limit;++row)
        for (const auto& group : groups)
            for (std::size_t i=0;i+1<group.size() && result.size()<limit;++i) {
                auto p=result[row];
                std::swap(p[group[i]],p[group[i+1]]);
                if (std::find(result.begin(),result.end(),p)==result.end()) result.push_back(p);
            }
    return result;
}

// Estimate error on the requested incoherent sum, after all interference
// within each spin state. Error is carried in units of machine epsilon.
// This is a forward estimate, not a certificate for the kinematic inputs.
struct projection_sum {
    ldouble value = 0, error = 0;
    void add(const conditioned_complex& a, ldouble weight) {
        const auto e = a.error * std::numeric_limits<ldouble>::epsilon();
        const auto v = std::norm(a.value);
        value += weight * v;
        error += weight * (2 * magnitude(a.value) + e) * e;
    }
    bool reliable() const {
        const auto eps = std::numeric_limits<ldouble>::epsilon();
        return std::isfinite(value) && std::isfinite(error) &&
               value >= std::numeric_limits<ldouble>::min() &&
               error <= std::sqrt(eps) * value;
    }
};

// The available Bose permutations exchange massless legs only. The massive
// projection index and its longitudinal weight stay the same in every trial.
template<class Process, std::size_t Count, class Orders, class Evaluate>
ldouble sum_projections(const Process& process, const typename Process::Momenta& point,
                        const typename Process::Spins& fixed, const ldouble (&weight)[Count],
                        const Orders& orders, Evaluate evaluate) {
    const auto threshold = 1/std::sqrt(std::numeric_limits<ldouble>::epsilon());
    const auto* values = evaluate(process, fixed);
    auto acceptable = [&](const auto& x) { return relative_condition(x) <= threshold; };
    std::vector<conditioned_complex> best;
    if (orders.size() > 1 && !std::all_of(values, values + Count, acceptable)) {
        // A very small amplitude can have a large relative error with
        // negligible effect on the sum. Never apply this to polarized calls.
        projection_sum sum;
        for (std::size_t i = 0; i < Count; ++i) sum.add(values[i], weight[i]);
        if (sum.reliable()) return sum.value;
        // The next call can reuse or grow the thread-local tensor workspace.
        best.assign(values, values + Count);
        auto other = process;
        for (std::size_t k = 1; k < orders.size(); ++k) {
            typename Process::Momenta permuted;
            typename Process::Spins spins;
            for (std::size_t i = 0; i < fixed.size(); ++i) {
                permuted[i] = point[orders[k][i]];
                spins[i] = fixed[orders[k][i]];
            }
            other.set_momenta(permuted);
            const auto* trial = evaluate(other, spins);
            bool done = true;
            for (std::size_t i = 0; i < Count; ++i) {
                const auto old = relative_condition(best[i]);
                if (old <= threshold) continue;
                const auto next = relative_condition(trial[i]);
                if (next < old) best[i] = trial[i];
                if (next > threshold) done = false;
            }
            if (done) break;
        }
        values = best.data();
    }
    ldouble total = 0;
    for (std::size_t i = 0; i < Count; ++i)
        total += weight[i]*std::norm(values[i].value);
    return total;
}
} // namespace hepcat_spinas
