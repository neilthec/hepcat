#include "ordered_residues.hpp"
#include "pole_fit.hpp"
#include "high_energy_chart.hpp"
#include <algorithm>
#include <numeric>

namespace hepcat {
using namespace pole_fit;
namespace {
// The ordered ansatz can be incomplete. Bound its memory use and report
// exhaustion rather than publishing a partial reconstruction.
constexpr std::size_t column_limit = 4096;
// A massive vector of coherent spin is represented by |i>[i|. Contract its
// two endpoints either with another polarization or with an external momentum.
// All such external spinors are fixed under the coherent transverse shift.
std::vector<tensor> polarization_numerators(Algebra &a, std::vector<int> vectors, int budget) {
    const int n = a.masses().size();
    const auto spin = [&](int i, bool angle) {
        return a.call("Spinor", {a.atom("\"Spin\""), a.atom(angle ? "\"Angle\"" : "\"Square\""), a.integer(i)});
    };
    const auto bracket = [&](int i, int j, bool angle) {
        return a.call("SpinorChain", {spin(i, angle), spin(j, angle)});
    };
    ids factors;
    std::vector<tensor> result;
    auto dots = [&](auto self, int start, int degree) -> void {
        if (result.size() >= column_limit)
            throw residue_unsupported("ordered polarization numerator budget exhausted");
        result.push_back({a.mul(factors), degree});
        if (degree + 2 > budget)
            return;
        for (int i = 1; i < n; ++i)
            for (int j = i + 1; j < n; ++j) {
                const int label = i * n + j;
                if (label < start)
                    continue;
                factors.push_back(a.call("MomProd", {a.integer(i), a.integer(j)}));
                self(self, label, degree + 2);
                factors.pop_back();
            }
    };
    auto build = [&](auto self, const std::vector<int> &legs, int degree) -> void {
        if (legs.empty()) {
            dots(dots, 0, degree);
            return;
        }
        const int i = legs.front();
        std::vector<int> rest(legs.begin() + 1, legs.end());
        for (std::size_t k = 0; k < rest.size(); ++k) {
            const int j = rest[k];
            auto left = rest;
            left.erase(left.begin() + k);
            factors.push_back(a.mul({bracket(i, j, true), bracket(i, j, false)}));
            self(self, left, degree);
            factors.pop_back();
        }
        if (degree >= budget)
            return;
        // Drop p_i and eliminate one more momentum by conservation.
        const int omit = i == n ? n - 1 : n;
        for (int j = 1; j <= n; ++j)
            if (j != i && j != omit) {
                factors.push_back(
                    a.call("SpinorChain", {spin(i, true), a.call("Mom", {a.integer(j)}), spin(i, false)}));
                self(self, rest, degree + 1);
                factors.pop_back();
            }
    };
    build(build, vectors, 0);
    return result;
}

// Two tree splits can occur in one term if one of their four intersections
// is empty. Different exchanged species on the same split are alternatives.
bool compatible_splits(const numerator_shell &left, const numerator_shell &right, int n) {
    unsigned regions = 0;
    for (int i = 1; i <= n; ++i) {
        const bool l = std::find(left.legs.begin(), left.legs.end(), i) != left.legs.end();
        const bool r = std::find(right.legs.begin(), right.legs.end(), i) != right.legs.end();
        regions |= 1u << (2 * l + r);
    }
    return regions != 15 && regions != 9 && regions != 6;
}

Id match_order(Algebra &a, const std::vector<cut> &channels, int n, const std::vector<int> &spins,
               const std::vector<int> &vectors, const std::set<Id> &masses, Id unit, parameter_grid &points,
               const samples &controls, const samples &audit, std::map<int, std::vector<tensor>> &tensors,
               factorization_report &report) {
    const bool fermions = std::find(spins.begin(), spins.end(), 1) != spins.end();
    const int spinor_pairs = std::accumulate(spins.begin(), spins.end(), 0) / 2;
    std::vector<int> leg_order(n);
    std::iota(leg_order.begin(), leg_order.end(), 0);
    Id sum = a.integer(0);
    report.workers = 1;
    report.channels = channels.size();
    for (std::size_t i = 0; i < channels.size(); ++i) {
        const auto &c = channels[i];
        if (agrees(a, c, sum, controls, 11457, report))
            continue;
        std::vector<tensor> basis;
        std::vector<const cut *> poles{&c};
        auto append = [&](auto self, std::size_t start, Id inverse) -> void {
            const int k = poles.size(), budget = 2 * k - 1;
            if (!tensors.count(budget)) {
                auto numerators = fermions
                                      ? spin_tensors(a, spins, budget, {}, leg_order, 0, true, column_limit)
                                      : polarization_numerators(a, vectors, budget);
                tensors.emplace(budget, std::move(numerators));
            }
            if (tensors.at(budget).size() > column_limit - basis.size())
                throw residue_unsupported("ordered residue basis budget exhausted on " +
                                          a.format(c.propagator));
            for (const auto &t : tensors.at(budget))
                basis.push_back({a.mul({inverse, t.expression}), t.insertions - 2 * (k - 1)});
            if (k >= n - 3)
                return;
            for (std::size_t j = start; j < channels.size(); ++j) {
                const auto &other = channels[j];
                if (!other.supplied || !std::all_of(poles.begin(), poles.end(), [&](const cut *p) {
                        return compatible_splits(p->shell, other.shell, n);
                    }))
                    continue;
                poles.push_back(&other);
                self(self, j + 1, a.mul({inverse, a.pow(other.propagator, -1)}));
                poles.pop_back();
            }
        };
        append(append, i + 1, a.integer(1));
        auto correction = pole_correction(a, c, sum, basis, masses, unit, spinor_pairs, points, controls, true,
                                          fermions, report);
        if (!correction)
            throw residue_unsupported("ordered numerator basis did not reproduce the deficit on " +
                                      a.format(c.propagator));
        ++report.retained_updates;
        report.candidates += basis.size();
        sum = a.add({sum, *correction});
    }
    for (const auto &c : channels)
        if (!agrees(a, c, sum, audit, 99357, report))
            throw residue_unsupported("ordered reconstruction failed its independent residue check");
    return sum;
}
} // namespace

ordered_result ordered_residue_reconstruction(Algebra &a, const amplitude &process, const model &vertices,
                                              factorization_report &report) {
    const int n = a.masses().size();
    if (process.particles().size() != a.masses().size())
        throw std::invalid_argument("missing external particle information");
    if (n < 5 || vertices.is_feynman())
        throw residue_unsupported(
            "ordered transverse reconstruction needs at least five external legs and constructive models");
    std::vector<int> spins, vectors;
    for (int i = 0; i < n; ++i) {
        const auto &p = vertices.particle(process.particles()[i]);
        if (p.color != 1 || p.spin2 < 0 || p.spin2 > 2 || p.mass == "0")
            throw residue_unsupported("the transverse basis supports massive color-singlet external states of "
                                      "spin zero, one-half or one");
        spins.push_back(p.spin2);
        if (p.spin2 == 2)
            vectors.push_back(i + 1);
    }
    for (const auto &vertex : vertices.vertices())
        if (vertex.legs.size() == process.particles().size() &&
            std::is_permutation(vertex.legs.begin(), vertex.legs.end(), process.particles().begin()))
            throw residue_unsupported("an independent elementary contact requires boundary information");
    const auto inventory = validation_detail::validation_inventory(
        a, process, amp_expression("0", process.external_masses()), false);
    auto channels = inventory.channels;
    std::stable_sort(channels.begin(), channels.end(),
                     [&](const cut &l, const cut &r) { return a.cost(l.target) < a.cost(r.target); });
    ids roots = a.masses();
    std::set<Id> masses(roots.begin(), roots.end());
    for (const auto &c : channels) {
        roots.push_back(c.target);
        masses.insert(a.parse(c.shell.mass));
    }
    // A mass can enter a coupling even if its particle is never exchanged.
    // Count its dimension when lifting the sampled coefficients back to the model.
    std::set<Id> active;
    auto collect = [&](auto self, Id id) -> void {
        if (!active.insert(id).second)
            return;
        for (Id child : a.node(id).args)
            self(self, child);
    };
    for (Id root : roots)
        collect(collect, root);
    for (Id mass : masses)
        collect(collect, mass);
    for (const auto &particle : vertices.particles()) {
        Id mass = a.parse(particle.mass);
        if (active.count(mass))
            masses.insert(mass);
    }
    roots.insert(roots.end(), masses.begin(), masses.end());
    const bool symbolic = std::any_of(active.begin(), active.end(), [&](Id id) {
        return a.node(id).head == "ModelParameter";
    });
    // With numerical couplings only, the kinematic samples still vary.
    auto assignments = [&](unsigned first) {
        return symbolic ? model_points(a, vertices, roots, {first}) : samples(1);
    };
    parameter_grid points(assignments);
    const auto controls = assignments(1009);
    const auto audit = assignments(1077);
    if (controls.empty() || audit.empty())
        throw residue_unsupported("no independent rational model assignments");
    std::vector<numerator_shell> shells;
    for (const auto &channel : channels)
        shells.push_back(channel.shell);
    if (!transverse_quadratic_channels(a, shells, controls.front()))
        throw residue_unsupported("no nondegenerate conserved transverse shift for the physical channels");
    const Id unit = vectors.empty() ? a.masses().front() : a.masses()[vectors.front() - 1];
    // A term with k moving quadratic denominators admits at most 2k-1
    // powers of momentum in its numerator if it is to vanish at infinity.
    std::map<int, std::vector<tensor>> tensors;
    std::vector<std::vector<cut>> orders{channels, inventory.channels};
    std::reverse(channels.begin(), channels.end());
    orders.push_back(std::move(channels));
    std::set<ids> tried;
    std::optional<ordered_result> best;
    std::pair<std::size_t, std::size_t> best_score{};
    std::string reason;
    for (const auto &order : orders) {
        ids keys;
        for (const auto &c : order)
            keys.push_back(c.propagator);
        if (!tried.insert(keys).second)
            continue;
        factorization_report attempt;
        try {
            Id raw = match_order(a, order, n, spins, vectors, masses, unit, points, controls, audit, tensors,
                                 attempt);
            amp_expression reduced(a, raw, process.external_masses());
            reduced.reduce();
            const Id reduced_root = validation_detail::import_expression(a, reduced);
            Id compact = contract_model_couplings(a, reduced_root, vertices);
            compact = collect_scalar_factors(a, compact, 3);
            compact = collect_simple_fractions(a, compact);
            compact = collect_parameter_monomials(a, compact);
            auto score = [&](Id id) {
                return std::make_pair(reported_expression_complexity(a, id), a.cost(id));
            };
            if (score(reduced_root) < score(compact))
                compact = reduced_root;
            const auto size = score(compact);
            if (!best || size < best_score) {
                best = ordered_result{raw, compact};
                best_score = size;
                report = attempt;
            }
        } catch (const residue_unsupported &e) {
            reason = e.what();
        }
    }
    if (!best)
        throw residue_unsupported("ordered physical-pole reconstruction: " + reason);
    report.channel_orders = tried.size();
    return *best;
}

} // namespace hepcat
