// Signed tests of the optional QED sewing generator. The Feynman reference is
// evaluated only after the symbolic QED expression has been generated.
#include "amplitude.hpp"
#include "qed_sewing.hpp"
#include "validation_dirac_current.hpp"
#include <algorithm>
#include <iomanip>
#include <iostream>

using namespace hepcat;
namespace {
void require(bool pass, const std::string& message) {
    if (!pass) throw std::runtime_error(message);
}

void check(const std::vector<std::string>& legs, const model& blocks,
           generation_references policy, unsigned points, bool compare_expanded,
           validation::real mass = 1, validation::real charge = 1.L/3) {
    using namespace validation;
    const auto result = generate_qed_amitude(legs, blocks, policy);
    const auto values = model_parameters(blocks, {{"Me", mass}, {"EE", charge}});
    auto sewn = result.evaluator(values);
    std::vector<real> masses;
    std::vector<int> roles;
    for (const auto& leg : legs) {
        roles.push_back(leg == "e" ? 1 : leg == "E" ? -1 : leg == "A.+" ? 2 : -2);
        masses.push_back(leg == "e" || leg == "E" ? mass : 0);
    }
    dirac_current::recursion reference(roles);
    Algebra algebra;
    std::optional<expression_evaluator> expanded;
    if (compare_expanded) {
        auto exact = result.expanded();
        auto id = validation_detail::import_expression(algebra, exact);
        expanded.emplace(algebra, id, values);
    }
    std::string process;
    for (const auto& leg : legs) process += (process.empty() ? "" : ",") + leg;
    real worst = 0;
    for (unsigned i = 0; i < points; ++i) {
        auto seed = 2026112711u + i;
        auto p = sample_point(masses, seed);
        const auto value = sewn(p);
        auto compare = [&](complex other, const char* test) {
            const auto scale = std::max(std::abs(other), std::abs(value));
            const real residual = scale == 0 ? 0 : std::abs(other - value)/scale;
            if (!std::isfinite(residual) || !std::isfinite(scale) || scale == 0 || residual > 1e-7L)
                throw std::runtime_error(process + " " + test + " at seed " + std::to_string(seed) +
                                         ", relative discrepancy " + std::to_string(residual));
            worst = std::max(worst, residual);
        };
        compare(reference(p, charge, dirac_current::gauge::independent), "signed Feynman");
        if (expanded) compare((*expanded)(p), "explicit permutation sum");
    }
    std::cout << process << ' ' << (policy == generation_references::cyclic ? "AllSpurious" : "AllPhysical")
              << "  orbits=" << result.orbit_count() << "  signed points=" << points
              << "  max relative difference=" << std::setprecision(5) << worst << std::endl;
}
}
int main(int argc, char** argv) try {
    if (argc < 2 || argc == 3 || argc > 6) throw std::invalid_argument("Use MODEL_ROOT [LEGS POINTS [PAIRS [NEGATIVE PHOTONS]]]");
    const std::filesystem::path root(argv[1]);
    model blocks(root/"tests/reference-models/qed-sewing", 3, "qed-test");
    model vertices(root/"models", 3, "qed-test");
    if (argc > 2) {
        const int n = std::stoi(argv[2]), samples = std::stoi(argv[3]);
        if (n < 4 || n > 10 || samples < 1) throw std::invalid_argument("Invalid sweep dimensions");
        const int selected_pairs = argc > 4 ? std::stoi(argv[4]) : 0;
        const int selected_minus = argc > 5 ? std::stoi(argv[5]) : -1;
        if ((argc > 4 && (selected_pairs < 1 || selected_pairs > n/2)) ||
            (argc > 5 && (selected_minus < 0 || selected_minus > n-2*selected_pairs)))
            throw std::invalid_argument("No such charged-pair sector or photon helicity class");
        for (int pairs = 1; 2*pairs <= n; ++pairs) {
            if (selected_pairs && selected_pairs != pairs) continue;
            std::vector<std::string> legs;
            for (int k = 0; k < pairs; ++k) { legs.push_back("e"); legs.push_back("E"); }
            if (pairs == 2) std::swap(legs[2], legs[3]);
            legs.resize(n, "A.+");
            for (int minus = 0; minus <= n-2*pairs; ++minus) {
                if (minus) legs[n-minus] = "A.-";
                if (selected_minus >= 0 && selected_minus != minus) continue;
                for (auto pref : {generation_references::physical, generation_references::cyclic})
                    check(legs, blocks, pref, samples, n <= 6);
            }
        }
        return 0;
    }
    require(generate_qed_amitude({"A.+","A.-","A.+","A.-"},blocks).expanded().str() == "0", "pure photons");
    require(generate_qed_amitude({"e","e","A.+","A.-"},blocks).expanded().str() == "0", "charge conservation");
    bool rejected = false;
    try { generate_qed_amitude({"e","E","A.+","A.-"}, vertices); }
    catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "Need open emission and four-fermion blocks");
    auto evaluate = generate_qed_amitude({"e","E","A.+","A.-"},blocks).evaluator(
        validation::model_parameters(blocks));
    auto incomplete = validation::sample_point({1,1,0,0},8131);
    incomplete.scalar_products.clear();
    rejected = false;
    try { evaluate(incomplete); }
    catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "Incomplete phase-space point should report an input error");
    for (auto pref : {generation_references::physical, generation_references::cyclic}) {
        check({"E","e","A.-","A.+"}, blocks, pref, 8, true, 0.37L, -0.71L);
        check({"e","E","A.-","E","e"}, blocks, pref, 8, true, 2.1L, -0.23L);
    }
    model lower(root/"models", 4, "qed-test");
    for (const std::vector<std::string>& process : std::vector<std::vector<std::string>>{
           {"e","E","A.+","A.-"}, {"e","E","E","e"}, {"e","E","A.+","A.-","A.+"},
           {"e","E","E","e","A.-"}}) {
        for (auto pref : {generation_references::physical, generation_references::cyclic}) {
            check(process, blocks, pref, 8, true);
            if (process.size() > 4) continue;
            amplitude amp(process, vertices, lower);
            construct_options options;
            options.workers = 1;
            options.validation.seed = 2026112710;
            options.pole_preference = pref;
            const auto& constructed = amp.construct(options);
            const auto independent = generate_qed_amitude(process, blocks, pref).expanded();
            identity_check_options signed_test;
            signed_test.samples = 32;
            signed_test.seed = 2026112720;
            require(constructed.check_identity(independent, signed_test).passed(), "signed constructive comparison");
        }
    }
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
