// The same analytic five-point expression must work when the lepton masses
// coincide and when the weak mixing angle changes.
#include "amplitude.hpp"
#include "reduce.hpp"
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <set>
#include <string>
#include <vector>

using namespace hepcat;

// A fit can pass the residue tests but trade a chirality flip for an
// insertion divided by the external fermion mass. Inspect the final formula
// independently of the constructor's ranking.
bool has_reciprocal_mass(const Algebra& tree, Id root, Id mass) {
    std::set<Id> visited;
    auto visit = [&](auto self, Id id) -> bool {
        if (!visited.insert(id).second) return false;
        const auto& node = tree.node(id);
        mpq_class exponent;
        if (node.head == "Power" && node.args.front() == mass &&
            tree.number(node.args.back(), exponent) && exponent < 0) return true;
        return std::any_of(node.args.begin(), node.args.end(), [&](Id child) { return self(self, child); });
    };
    return visit(visit, root);
}

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("Expected the HEPCAT repository root");
    const std::filesystem::path root(argv[1]);
    const model vertices(root / "models", 1, "SM"), channels(root / "models", 2, "SM");
    amplitude process({"e", "E", "m", "M", "h"}, vertices, channels);
    construct_options options;
    options.workers = 1;
    options.validation.seed = 52731;
    const auto amplitude = process.construct(options);
    process.set_feynman_model(model(root / "tests/reference-models/calchep", 1, "Feynman"));
    for (long double muon_mass : {0.0005L, 0.23L}) {
        validation_options check = options.validation;
        check.workers = 1;
        check.parameters = {{"Me", 0.0005L}, {"Mm", muon_mass}, {"SW", 0.41L}};
        const auto report = process.validate(amplitude, check);
        bool signed_match = false;
        for (const auto& row : report.numerical) {
            if (row.kind == "Feynman") {
                signed_match = row.status == check_outcome::pass && row.compared == check.points;
                std::cout << "Muon mass " << muon_mass << ", " << row.compared << " signed points, "
                          << row.failures << " mismatches.\n";
            }
        }
        if (!signed_match || !report.passed()) return 1;
    }
    options.ordered_transverse_reconstruction = true;
    const model reference(root / "tests/reference-models/calchep", 1, "Feynman");
    const std::vector<std::vector<std::string>> processes{
        {"e", "E", "A.+", "A.+", "A.-"}, {"e", "E", "A.+", "A.-", "A.-"}, {"e", "E", "A.+", "A.+", "h"},
        {"e", "E", "Z", "Z", "h"}, {"m", "M", "Z", "Z", "h"}};
    for (const auto& legs : processes) {
        hepcat::amplitude ordered(legs, vertices, channels);
        ordered.set_feynman_model(reference);
        const auto& expression = ordered.construct(options);
        Algebra tree;
        const auto root_id = tree.parse(expression.str());
        const auto& run = ordered.last_construction();
        const auto label = legs[0] + "," + legs[1] + "," + legs[2] + "," + legs[3] + "," + legs[4];
        if (run.final_method != reconstruction_method::ordered || !run.validation.passed())
            throw std::runtime_error(label + ": incomplete ordered validation");
        if (has_reciprocal_mass(tree, root_id, tree.parse(vertices.particle(legs.front()).mass)))
            throw std::runtime_error(label + ": ordered amplitude acquired an inverse fermion mass");
        if (!channels.nonphysical_denominators(legs, expression).empty())
            throw std::runtime_error(label + ": unexpected kinematic denominator");
        std::cout << label << " ordered complexity " << expression.complexity() << '\n';
    }
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
