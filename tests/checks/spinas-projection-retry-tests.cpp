// HEPCAT, Copyright (C) 2026 Neil Christensen. GPL-3.0-or-later.
// Exercise the generated spin-sum runtime without loading a model or export.
#include "spinas-conditioning.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using hepcat_spinas::conditioned_complex;
using hepcat_spinas::sum_projections;
using Limits = std::numeric_limits<ldouble>;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

void check_magnitudes() {
    using hepcat_spinas::magnitude;
    require(magnitude(cdouble{}) == 0, "Zero magnitude changed");
    for (cdouble z : {cdouble(-3, 4), cdouble(1, -2),
                      cdouble(Limits::max()/4, Limits::max()/3),
                      cdouble(Limits::min(), -2*Limits::min())}) {
        const auto ratio = magnitude(z)/std::abs(z);
        require(std::abs(ratio-1) <= 4*Limits::epsilon(), "Incorrect finite magnitude");
    }
    require(std::isinf(magnitude(cdouble(Limits::infinity(), 0))), "Infinity was lost");
    require(std::isnan(magnitude(cdouble(0, Limits::quiet_NaN()))), "NaN was lost");
}

void check_projection_bounds() {
    // The large tensor can request more checks, but must not hide cancellation.
    using namespace hepcat_spinas;
    const cdouble samples[] = {{}, {3,-4}, {-2,7}, {1,0}, {0,-1}, {1e-18,2e-18}};
    for (const auto x : samples) {
        const auto a = projection_input(x);
        require(a.value == x && a.error >= std::abs(x), "Input bound underestimated");
        for (const auto y : samples) {
            const auto b = projection_input(y);
            const auto direct = conditioned_complex(x) * conditioned_complex(y);
            auto fast = projection_product(a,b);
            require(std::abs(direct.value-fast.value) <= 4*Limits::epsilon()*std::abs(direct.value)
                    && fast.error >= direct.error*(1-4*Limits::epsilon()), "Bad product bound");
            projection_add(fast, -fast);
            projection_sum total;
            total.add(fast, 1);
            require(fast.value == cdouble{} && (direct.error==0 || !total.reliable()),
                    "Cancellation escaped projection retry");
        }
    }
}

// Three interchangeable massless legs and one massive vector. The distinct
// momentum tags expose a reversed permutation even for equal helicities.
struct Process {
    using Momenta = hepcat_spinas::Momenta<4>;
    using Spins = std::array<int, 4>;
    Momenta point{};
    void set_momenta(const Momenta& p) { point = p; }
};

void check_projections() {
    Process::Momenta point{};
    for (std::size_t i = 0; i < point.size(); ++i) point[i][0] = i + 1;
    const Process process{point};
    const Process::Spins fixed{2, -2, 2, 0};
    const ldouble weight[] = {1, 0.5, 1};
    const auto limit = 1/std::sqrt(Limits::epsilon());
    const auto orders = hepcat_spinas::bose_permutations<4>({{0, 1, 2}});
    std::size_t calls = 0;
    std::vector<conditioned_complex> workspace(3);

    // At the threshold, and for an exact zero, no retry is necessary.
    auto stable = [&](const Process&, const Process::Spins&) {
        ++calls;
        workspace[0] = {cdouble(1, 0), limit};
        workspace[1] = {cdouble(3, 4), 1};
        workspace[2] = conditioned_complex{};
        return workspace.data();
    };
    const auto first = sum_projections(process, point, fixed, weight, orders, stable);
    require(calls == 1 && first == 13.5, "Stable projections retried or misweighted");

    // A badly conditioned projection can have negligible absolute error
    // in the requested sum. Preserve the term but avoid a retry.
    calls = 0;
    auto negligible = [&](const Process&, const Process::Spins&) {
        ++calls;
        workspace[0] = {cdouble(1, 0), 1};
        workspace[1] = {cdouble(1e-4, 0), limit};
        workspace[2] = conditioned_complex{};
        return workspace.data();
    };
    const auto small = sum_projections(process, point, fixed, weight, orders, negligible);
    require(calls == 1 && std::abs(small - (ldouble(1)+ldouble(5e-9))) < 2*Limits::epsilon(),
            "Lost a small projection or repeated an already accurate sum");
    hepcat_spinas::projection_sum cancelled;
    cancelled.add({cdouble{}, 10}, 1);
    require(!cancelled.reliable(), "Zero with unresolved error passed the sum check");

    // Each call overwrites shared storage. The second retry also reallocates
    // it. Only the previously unresolved projections may change.
    calls = 0;
    auto recover = [&](const Process& current, const Process::Spins& spins) {
        const auto& order = orders.at(calls);
        for (std::size_t i = 0; i < spins.size(); ++i) {
            require(current.point[i] == point[order[i]] && spins[i] == fixed[order[i]],
                    "Inconsistent spin and momentum permutation");
        }
        if (calls == 2) workspace.reserve(workspace.capacity()+1);
        workspace[0] = {cdouble(calls == 0 ? 2 : 99, 0), 1};
        workspace[1] = {cdouble(calls == 1 ? 3 : 10, 4), calls == 0 ? 20*limit : 1};
        workspace[2] = calls == 0 ? conditioned_complex(cdouble(Limits::quiet_NaN(), 0), 0)
                                  : conditioned_complex(cdouble(0, 5), calls == 1 ? 10*limit : 1);
        ++calls;
        return workspace.data();
    };
    const auto recovered = sum_projections(process, point, fixed, weight, orders, recover);
    require(calls == 3 && recovered == 41.5, "Per-projection selection or early exit failed");
    require(process.point == point, "Retry mutated the original process");

    // No ordering satisfies the threshold. The middle candidate has the
    // largest absolute error but the lowest relative error of the three.
    const std::vector<std::array<std::size_t, 4>> subset{
        {0, 1, 2, 3}, {1, 2, 0, 3}, {2, 0, 1, 3}};
    const conditioned_complex candidates[] = {
        {cdouble(1, 0), 4*limit}, {cdouble(8, 0), 16*limit}, {cdouble(2, 0), 6*limit}};
    calls = 0;
    auto difficult = [&](const Process& current, const Process::Spins& spins) {
        const auto& order = subset.at(calls);
        require(current.point[0] == point[order[0]] && spins[0] == fixed[order[0]],
                "Incorrect cyclic permutation");
        workspace[0] = candidates[calls++];
        workspace[1] = workspace[2] = conditioned_complex{};
        return workspace.data();
    };
    const auto best = sum_projections(process, point, fixed, weight, subset, difficult);
    require(calls == subset.size() && best == 64, "Lost best result on exhausted retries");
}
} // namespace

int main() try {
    check_magnitudes();
    check_projection_bounds();
    check_projections();
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
