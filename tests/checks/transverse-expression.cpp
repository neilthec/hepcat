// Compare the newly constructed native expression to independently contracted
// Feynman diagrams on real 2 -> n-2 kinematics. Optional arguments after the
// model directory select a different all-incoming scalar/vector family.
#include "amplitude.hpp"
#include "../SM-6-point/expression-archive.hpp"
#include "high_energy_chart.hpp"
#include "pole_fit.hpp"
#include "transverse_expression.hpp"
#include "ordered_shift.hpp"
#include "validation_feynman.hpp"
#include "validation_inventory.hpp"
#include "validation_numeric.hpp"
#include "validation_precision_parameters.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

using namespace hepcat;
namespace {
void require(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}

Id reference(Algebra &a, amplitude &process, const std::filesystem::path &models) {
    process.set_feynman_model(model(models.parent_path() / "tests/reference-models/calchep", 1, "SM"));
    process.generate_feynman_diagrams(2);
    std::map<Id, Id> known;
    auto zero_width = [&](auto &self, Id id) -> Id {
        if (auto it = known.find(id); it != known.end())
            return it->second;
        auto n = a.node(id);
        if (n.args.empty())
            return id;
        for (auto &child : n.args)
            child = self(self, child);
        if (n.head == "PropDen" && n.args.size() == 3)
            n.args.pop_back();
        if (n.head == "VectorSpinIndex")
            n.head = "ConstructiveDiagrams`VectorSpinIndex";
        return known[id] = a.call(n.head, std::move(n.args));
    };
    std::vector<Id> terms;
    for (const auto &row : process.feynman_diagrams()) {
        auto diagram = feynman_to_spinors(a, a.parse(row.expression.str()));
        terms.push_back(zero_width(zero_width, diagram));
    }
    return a.add(std::move(terms));
}
} // namespace

int main(int argc, char **argv) try {
    if (argc < 2)
        throw std::runtime_error("Supply the HEPCAT model directory and optionally the external labels");
    const std::filesystem::path path = std::filesystem::canonical(argv[1]);
    model vertices(path, 1, "SM"), lower(path, 2, "SM");
    std::vector<std::string> legs = {"W+", "W-", "Z", "h", "h"};
    if (argc > 2)
        legs.assign(argv + 2, argv + argc);
    amplitude process(legs, vertices, lower);
    transverse_expression_options options;
    require(!reconstruct_transverse_expression(process, vertices, options).expression,
            "missing boundary accepted");
    options.vanishing_boundary = true;
    require(!reconstruct_transverse_expression(process, vertices, options).expression,
            "missing lower products accepted");
    amplitude massless({"W+", "W-", "A.+", "h", "h"}, vertices, lower);
    const auto rejected = reconstruct_transverse_expression(massless, vertices, options);
    require(!rejected.expression && rejected.detail.find("fully massive") != std::string::npos,
            "massless input accepted or wrong failure reason");
    if (argc == 2) {
        const auto contact = reconstruct_transverse_expression(process, lower, options);
        require(!contact.expression && contact.detail.find("boundary information") != std::string::npos,
                "full-multiplicity contact accepted as a pole reconstruction");
    }
    process.generate_factorization_products(2);
    auto limited = options;
    limited.max_arena_nodes = 1;
    require(!reconstruct_transverse_expression(process, vertices, limited).expression, "ignored node limit");
    if (argc == 2) {
        limited = options;
        limited.max_chain_terms = 0;
        const auto capped = reconstruct_transverse_expression(process, vertices, limited);
        require(!capped.expression && capped.detail.find("rank-one insertions") != std::string::npos,
                "ignored chain expansion limit");
    }
    if (const auto *limit = std::getenv("HEPCAT_TRANSVERSE_TEST_NODE_LIMIT"))
        options.max_arena_nodes = std::stoull(limit);
    auto start = std::chrono::steady_clock::now();
    const auto result = reconstruct_transverse_expression(process, vertices, options);
    std::cout << result.detail << " Cuts " << result.cuts << ", unique nodes " << result.unique_nodes
              << ", unfolded nodes " << result.expanded_nodes << ", regular witnesses "
              << result.regularity_witnesses << ", seconds "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << std::endl;
    require(result.expression && result.regularity_witnesses && result.expanded_nodes >= result.unique_nodes,
            "No witnessed reconstruction");
    // On the small regression, also check another transverse direction in two
    // prime fields. Only the complete lower-point amplitudes enter this test.
    Algebra a;
    std::vector<Id> ordered_masses;
    for (const auto &mass : process.external_masses())
        ordered_masses.push_back(a.parse(mass));
    a.setKinematics(ordered_masses, {});
    const auto candidate = validation_detail::import_expression(a, *result.expression);
    if (const char *output = std::getenv("HEPCAT_TRANSVERSE_OUTPUT")) {
        const std::filesystem::path destination(output), temporary(destination.string() + ".partial");
        if (std::filesystem::exists(destination) || std::filesystem::exists(temporary))
            throw std::runtime_error("Expression archive already exists");
        std::ofstream out(temporary);
        sm_catalog::write_expression(out, a, {legs, process.external_masses(), candidate});
        out.close();
        require(bool(out), "Incomplete expression archive");
        std::ifstream in(temporary);
        auto saved = sm_catalog::read_expression(in, a);
        require(saved.root == candidate && saved.particles == legs &&
                    saved.masses == process.external_masses(),
                "Archived expression differs from the constructed expression");
        std::filesystem::rename(temporary, destination);
        std::cout << "Saved exact expression graph at " << destination << std::endl;
    }
    std::set<Id> seen;
    auto check_endpoint = [&](auto &self, Id id) -> void {
        if (!seen.insert(id).second)
            return;
        const auto &node = a.node(id);
        require(node.head != "Transported" && node.head != "\"Xi\"", "internal spinor in final expression");
        for (Id child : node.args)
            self(self, child);
    };
    check_endpoint(check_endpoint, candidate);
    std::vector<int> colors;
    for (const auto &leg : legs) {
        const auto &v = vertices.particle(leg);
        colors.push_back(v.color == 3 && leg == v.antiname ? -3 : v.color);
    }
    const bool singlet = std::all_of(colors.begin(), colors.end(), [](int c) { return c == 1; });
    if (legs.size() == 5 && singlet) {
        auto inventory = validation_detail::validation_inventory(
            a, process, amp_expression("0", process.external_masses()), false);
        std::vector<std::pair<Id, Id>> cuts;
        auto roots = ordered_masses;
        for (const auto &c : inventory.channels) {
            if (c.supplied && c.target != a.integer(0)) {
                cuts.emplace_back(c.propagator, c.target);
                roots.push_back(c.target);
            }
        }
        auto bindings = pole_fit::model_points(a, vertices, roots, {607}).at(0);
        for (unsigned field = 0; field < 2; ++field) {
            auto values =
                transverse_residue_chart(a, cuts, {candidate}, 998 + field, 581 + field, bindings, field);
            require(values[0] == values[1],
                    "symbolic expression disagreed with the finite-field residue sum");
        }
    }
    std::optional<precise_ordered_shift_evaluator> color_control;
    if (!singlet)
        color_control.emplace(process, validation::parameters{}, 2);
    // Both reconstructions are complete before attaching the independent benchmark.
    const auto target = reference(a, process, path);
    const auto pars = validation::model_parameters(vertices);
    const auto exact = validation::precise_model_parameters(vertices);
    validation::expression_evaluator symbolic(a, candidate, pars, colors, &exact),
        independent(a, target, pars, colors, &exact);
    std::vector<validation::real> masses;
    std::vector<validation::precision::scalar> exact_masses;
    for (const auto &mass : process.external_masses()) {
        const auto m = a.parse(mass);
        masses.push_back(validation::evaluate_scalar(a, m, pars).real());
        exact_masses.push_back(validation::precise_scalar(a, m, exact).x);
    }
    long double max_native = 0, max_replay = 0;
    unsigned nonzero = 0, tested = 0;
    for (unsigned seed = 77539; nonzero < 12 && tested < 512; ++seed) {
        ++tested;
        const auto point = validation::sample_point(masses, seed);
        const auto x = symbolic(point), y = independent(point);
        const auto native_scale = std::max(std::abs(x), std::abs(y));
        if (native_scale)
            max_native = std::max(max_native, std::abs(x - y) / native_scale);
        const auto precise = validation::precision::reconstruct(point, exact_masses);
        const auto u = symbolic.precise(point, precise), v = independent.precise(point, precise);
        auto scale = std::max(u.magnitude(), v.magnitude());
        if (color_control) {
            const auto independent_shift = (*color_control)(precise, 877);
            const auto discrepancy = (independent_shift - u).magnitude();
            require(discrepancy <= scale * validation::precision::wide_real(1e-24L),
                    "Numerical and symbolic colored residues disagreed");
        }
        if (scale == 0)
            continue;
        if (v.magnitude() != 0)
            ++nonzero;
        auto relative = validation::precision::narrow_real((u - v).magnitude() / scale);
        max_replay = std::max(relative, max_replay);
        require(relative < 1e-24L, "independent signed physical-point precision comparison failed");
    }
    require(nonzero == 12, "Insufficient nonzero coherent color assignments");
    std::cout << tested << " signed physical points (" << nonzero
              << " nonzero), max relative discrepancy: native " << max_native << ", 160-bit " << max_replay
              << '\n';
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
