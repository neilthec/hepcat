// Explicit six-point integration regression. Compile with the native CMake target
// check_six_point_local_blocks, then run it with the models directory.
// --lower-only checks the two physical photon poles at four points.
// --higher-blocks also checks independently fitted five-point vector/scalar remainders.
#include "hepcat.hpp"
#include "local_completion.hpp"
#include "generation_plan.hpp"
#include "generation_sew.hpp"
#include "pole_fit.hpp"
#include "high_energy_chart.hpp"

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <set>
#include <vector>

namespace {
hepcat::amp_expression direct_vertex(const hepcat::model& model, const std::vector<std::string>& legs,
                                     const std::vector<std::string>& labels) {
    using namespace hepcat;
    Algebra a(&model.algebra());
    std::vector<Id> masses, terms;
    for (const auto& m : labels) masses.push_back(a.parse(m));
    a.setKinematics(masses, {});
    for (const auto& topology : generation::diagram_plans(model, legs))
        for (const auto& term : topology.terms)
            if (term.edges.empty()) {
                generation::plan single;
                single.terms.push_back(term);
                terms.push_back(generation::sew(a, model, legs, single, false, true, true));
            }
    return amp_expression(a, a.add(terms), labels);
}

void check_identical_slots(const hepcat::model& vertices) {
    using namespace hepcat;
    // A constituent need not be symmetric until combined with its seed.
    // At five points p1.p2 and p4.p5 differ even for equal external masses.
    std::vector<std::string> legs(5, "h"), labels(5, vertices.particle("h").mass);
    amp_expression constituent("MomProd[1,2]", labels);
    auto inserted = add_local_remainder(vertices, legs, constituent);
    auto actual = direct_vertex(inserted, legs, labels);
    Algebra a;
    std::vector<Id> masses;
    for (const auto& m : labels) masses.push_back(a.parse(m));
    a.setKinematics(masses, {});
    if (!equal_at_external_point(a, {{validation_detail::import_expression(a, actual),
                                      validation_detail::import_expression(a, constituent)}}, 49271, {}))
        throw std::runtime_error("Direct insertion permuted the fitted external labels");
}
void check_block(const hepcat::model& vertices, const hepcat::model& lower,
                 const std::vector<std::string>& legs, std::size_t expected_light) {
    using namespace hepcat;
    model effective = vertices;
    std::set<std::vector<std::string>> lower_rows;
    for (const auto& topology : generation::channel_plans(lower, legs))
        for (const auto& tree : topology.terms)
            for (const auto& v : tree.vertices) {
                const auto& sub = lower.vertices()[v.row].legs;
                if (sub.size() == 4 && sub.size() < legs.size() &&
                    std::all_of(sub.begin(), sub.end(), [&](const auto& l) { return vertices.particle(l).mass != "0"; }))
                    lower_rows.insert(sub);
            }
    for (const auto& sub : lower_rows) {
        auto block = local_completion_detail::lower_block(vertices, lower, effective, sub, 2);
        if (!block) throw std::runtime_error("Missing four-point input block");
        effective = add_local_remainder(effective, sub, *block);
    }
    auto supplement = local_completion_detail::lower_block(vertices, lower, effective, legs, 2);
    if (!supplement) throw std::runtime_error("Missing signed lower-point block");
    amplitude process(legs, vertices, lower);
    process.generate_factorization_products(2);
    Algebra a(&effective.algebra());
    std::vector<Id> masses;
    for (const auto& m : process.external_masses()) masses.push_back(a.parse(m));
    a.setKinematics(masses, {});
    // Reproduce the massive exchange terms independently from the diagram plans.
    // The supplementary block must account for the two photon channels as well.
    const auto inserted = add_local_remainder(effective, legs, *supplement);
    const auto before = direct_vertex(effective, legs, process.external_masses());
    const auto after = direct_vertex(inserted, legs, process.external_masses());
    std::vector<Id> pieces{validation_detail::import_expression(a, after),
                           a.mul({a.integer(-1), validation_detail::import_expression(a, before)})};
    for (const auto& topology : generation::diagram_plans(effective, legs)) {
        for (const auto& term : topology.terms) {
            if (std::all_of(term.edges.begin(), term.edges.end(), [&](const auto& e) {
                    return vertices.particle(e.particle_a).mass != "0";
                })) {
                generation::plan tree;
                tree.terms.push_back(term);
                pieces.push_back(generation::sew(a, effective, legs, tree, false, true, true));
            }
        }
    }
    const auto completion = amp_expression(a, a.add(pieces), process.external_masses());
    const auto inventory = validation_detail::validation_inventory(a, process, completion, false);
    const Id expected = validation_detail::import_expression(a, lower.retrieve_amplitude(legs));
    auto points = pole_fit::model_points(a, vertices, {inventory.final, expected}, {1021}, true);
    if (points.empty()) throw std::runtime_error("No independent four-vector test inputs");
    std::size_t light = 0;
    factorization_report report;
    std::vector<numerator_shell> allowed;
    for (const auto& cut : inventory.channels) {
        allowed.push_back(cut.shell);
        if (cut.shell.mass == "0") ++light;
        if (!pole_fit::agrees(a, cut, inventory.final, points, 98661, report))
            throw std::runtime_error("Wrong four-vector signed residue");
    }
    if (light != expected_light || !validation_detail::nonphysical_factors(a, inventory.final, allowed).empty())
        throw std::runtime_error("Incorrect physical pole structure");
    std::size_t draw = 48713;
    for (const auto& model_point : points) {
        for (unsigned k = 0; k < 3; ++k) {
            unsigned trial = 0;
            for (;; ++trial) {
                try {
                    if (!equal_at_external_point(a, {{inventory.final, expected}}, draw++, model_point))
                        throw std::runtime_error("Wrong signed four-vector amplitude away from the poles");
                    break;
                } catch (const residue_singular&) { if (trial == 31) throw; }
            }
        }
    }
    std::cout << "Signed lower-point block passed all original residues and independent off-pole comparisons.\n";
}
}

int main(int argc, char** argv) try {
    const std::string mode = argc == 3 ? argv[2] : "";
    if ((argc != 2 && argc != 3) || (!mode.empty() && mode != "--lower-only" && mode != "--higher-blocks"))
        throw std::invalid_argument("Pass the constructive models directory and optional block test");
    const hepcat::model vertices(argv[1], 1, "SM"), lower(argv[1], 2, "SM");
    check_identical_slots(vertices);
    check_block(vertices, lower, {"W+", "W-", "W+", "W-"}, 2);
    if (mode == "--lower-only") return 0;
    if (mode == "--higher-blocks") {
        check_block(vertices, lower, {"W+", "W-", "Z", "Z", "h"}, 0);
        check_block(vertices, lower, {"W+", "W-", "Z", "Z", "Z"}, 0);
        return 0;
    }
    hepcat::amplitude process({"W+", "W-", "Z", "h", "h", "h"}, vertices, lower.without_sewing_flags());
    hepcat::construct_options options;
    options.workers = 2;
    options.validation.points = 10000;
    options.validation.seed = 127319;
    const auto& expression = process.construct(options);
    const auto& validation = process.last_construction().validation;
    const auto physical = std::count_if(validation.checks.begin(), validation.checks.end(), [](const auto& test) {
        return test.kind == "Physical" && test.status == hepcat::check_outcome::pass;
    });
    if (process.last_factorization().route != "LocalLowerPointRemainders" ||
        physical != 25 || !validation.passed() || expression.leaf_count() <= 1)
        throw std::runtime_error("Failed the six-point lower-amplitude reconstruction regression");
    std::cout << "Passed all " << physical << " physical residues and the fixed-angle test at six points.\n";
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
