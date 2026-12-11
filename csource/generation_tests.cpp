#include "amplitude.hpp"
#include "generation_sew.hpp"
#include "pole_fit.hpp"
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>

using namespace hepcat;
namespace {
void require(bool condition, const char* why) {
    if (!condition) throw std::runtime_error(why);
}
template <class F> void rejects(F operation, const char* why) {
    try {
        operation();
    } catch (const std::exception&) {
        return;
    }
    throw std::runtime_error(why);
}
bool equal_rows(const std::vector<amplitude_item>& a, const std::vector<amplitude_item>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (a[i].expression.str() != b[i].expression.str() || a[i].shells.size() != b[i].shells.size())
            return false;
        for (std::size_t j = 0; j < a[i].shells.size(); ++j) {
            if (a[i].shells[j].legs != b[i].shells[j].legs || a[i].shells[j].mass != b[i].shells[j].mass)
                return false;
        }
        auto lhs = a[i].expression.discarded_remainder(), rhs = b[i].expression.discarded_remainder();
        if (bool(lhs) != bool(rhs) || (lhs && lhs->str() != rhs->str())) return false;
    }
    return true;
}
// Check the reference-free exchange on each massless pole before fitting a
// local term. Exercise both spin-one pairs and a vector pair joined to fermions.
void test_massive_vector_current(const model& vertices, const model& channels,
                                 const std::vector<std::string>& legs, unsigned expected_cuts,
                                 const std::string& charged_vector_mass = {}) {
    amplitude process(legs, vertices, channels);
    process.generate_factorization_products(1);
    Algebra a(&vertices.algebra());
    std::vector<Id> masses;
    for (const auto& mass : process.external_masses()) masses.push_back(a.parse(mass));
    a.setKinematics(masses, {});
    const auto cuts = validation_detail::validation_inventory(
        a, process, amp_expression("0", process.external_masses()), false);
    std::vector<Id> diagrams;
    for (const auto& tree : generation::spinor_tree_plans(vertices, legs))
        diagrams.push_back(generation::sew(a, vertices, legs, tree, false, true, true, true, true));
    const Id raw = a.add(std::move(diagrams));
    require(a.format(raw).find("\"Xi\"") == std::string::npos, "uncontracted reference on internal vector");
    factorization_report audit;
    unsigned checked = 0;
    for (const auto& cut : cuts.channels) {
        if (cut.shell.mass != "0" && cut.shell.mass != charged_vector_mass) continue;
        const auto points = pole_fit::model_points(a, vertices, {raw, cut.target}, {311, 347});
        require(!points.empty() && pole_fit::agrees(a, cut, raw, points, 9311, audit),
                "massive-vector current changes a signed exchange residue");
        ++checked;
    }
    require(checked == expected_cuts, "incomplete vector-current regression");
}
// Two lower three-vector amplitudes leave a local polynomial unfixed.
// Removing their common line must preserve both exchanges to the fermions,
// including the coherent helicity sum and the identical-fermion signs.
void test_vector_contacts(const model& sm) {
    const std::vector<std::string> legs{"b", "B", "Z", "W-", "t", "B"};
    Algebra a(&sm.algebra());
    std::vector<Id> masses;
    for (const auto& name : legs) masses.push_back(a.parse(sm.particle(name).mass));
    a.setKinematics(masses, {});
    bool massive = false, paired = false;
    for (const auto& plan : generation::spinor_tree_plans(sm, legs)) {
        const auto basis = generation::vector_contact_basis(a, sm, legs, plan);
        if (basis.empty()) continue;
        require(basis.size() == 3, "four vector currents should have three pairings");
        if (plan.terms.size() == 1) massive = true;
        else {
            paired = true;
            auto incomplete = plan;
            incomplete.terms.pop_back();
            require(generation::vector_contact_basis(a, sm, legs, incomplete).empty(),
                    "a missing helicity cannot provide a complete vector current");
        }
        for (Id term : basis) {
            const auto text = a.format(term);
            require(text.find("\"Upper\"") == std::string::npos && text.find("\"Lower\"") == std::string::npos &&
                    text.find("\"Xi\"") == std::string::npos, "vector contact has an open internal spin");
            require(text.find("ColorDelta") != std::string::npos, "current lost its color tensor");
            // A spin sum can distribute a pole across several summands.
            // Inspect distinct inverse propagators, including their momentum labels.
            std::set<Id> poles;
            auto visit = [&](auto&& self, Id id) -> void {
                const auto& n = a.node(id);
                if (n.head == "Power" && a.node(n.args[0]).head == "PropDen") {
                    require(a.node(n.args[1]).head == "-1", "expected a simple exchange pole");
                    poles.insert(n.args[0]);
                }
                for (Id child : n.args) self(self, child);
            };
            visit(visit, term);
            require(poles.size() == 2, "must retain the two outer poles only");
            for (Id pole : poles) {
                const auto& momentum = a.node(a.node(pole).args.at(0));
                const auto& labels = a.node(momentum.args.at(0)).args;
                std::set<int> pair;
                for (Id id : labels) pair.insert(a.leg(id));
                require(pair == std::set<int>{1,2} || pair == std::set<int>{1,6} ||
                        pair == std::set<int>{1,3,4,6} || pair == std::set<int>{1,2,3,4},
                        "a contact retained the bridge instead of a fermion exchange channel");
            }
        }
    }
    require(massive && paired, "missing a massive or helicity-summed vector correction");
}
// A four-vector contact can have a physical external massless leg. Its
// polarization must use the seed's reference policy, while the other exchange
// and its signed color coefficient must survive removal of the bridge.
void test_external_vector_contacts(const model& sm) {
    for (const std::string helicity : {"A.+", "A.-"}) {
        const std::vector<std::string> legs{"t", "B", helicity, "Z", "W-"};
        Algebra a(&sm.algebra());
        std::vector<Id> masses;
        for (const auto& leg : legs) masses.push_back(a.parse(sm.particle(leg).mass));
        a.setKinematics(masses, {});
        bool found = false;
        for (const auto& tree : generation::spinor_tree_plans(sm, legs)) {
            auto physical = generation::vector_contact_basis(a, sm, legs, tree);
            if (physical.empty()) continue;
            auto open = generation::vector_contact_basis(a, sm, legs, tree, false, false);
            require(physical.size() == 3 && open.size() == 3, "missing external vector pairings");
            found = true;
            for (std::size_t i = 0; i < physical.size(); ++i) {
                const auto text = a.format(physical[i]);
                require(text.find("\"Xi\"") == std::string::npos && text.find("\"Upper\"") == std::string::npos &&
                        text.find("\"Lower\"") == std::string::npos && text.find("ColorDelta") != std::string::npos,
                        "an external vector contact lost color or left an open internal or reference spinor");
                const auto fixed = a.format(open[i]);
                const auto handed = helicity == "A.+" ? "\"Angle\"" : "\"Square\"";
                require(fixed.find(std::string("Spinor[\"Xi\",") + handed + ",3]") != std::string::npos,
                        "the unprojected polarization must keep the external helicity and reference label");
                std::set<Id> poles;
                auto visit = [&](auto&& self, Id id) -> void {
                    const auto& n = a.node(id);
                    if (n.head == "PropDen") poles.insert(id);
                    for (Id child : n.args) self(self, child);
                };
                visit(visit, physical[i]);
                require(poles.size() == 1 && a.format(*poles.begin()).find("Multiparticle[1,2]") != std::string::npos,
                        "external vector contact must retain only the fermion-pair pole");
            }
        }
        require(found, "a minimal cubic with an external vector supplied no contact terms");
    }
}
} // namespace
int main(int argc, char** argv) {
    try {
        const std::filesystem::path models = argc > 1 ? argv[1] : "models";
        model qed(models, 3), qf(models, 4), sm(models, 1), sf(models, 2);
        test_vector_contacts(sm);
        test_external_vector_contacts(sm);
        test_massive_vector_current(sm, sf, {"W+", "W-", "W+", "W-"}, 2);
        test_massive_vector_current(sm, sf, {"e", "E", "W+", "W-"}, 2);
        // The W attached to unequal-mass leptons carries a longitudinal
        // current off shell. Dropping its self insertion changes the photon cut.
        test_massive_vector_current(sm, sf, {"e", "E", "W+", "m", "Nm"}, 4, sm.particle("W+").mass);
        std::vector<std::string> three = {"e", "E", "A.+", "A.+", "A.-"};
        amplitude serial(three, qed, qf), parallel(three, qed, qf);
        serial.generate_diagrams(1);
        require(serial.diagrams().size() == 6 && serial.factorization_products().empty(),
                "diagram-only generation");
        serial.generate_factorization_products(1);
        parallel.generate(4);
        require(parallel.last_worker_count() == 4 && parallel.factorization_products().size() == 6,
                "one combined queue");
        require(equal_rows(parallel.diagrams(), serial.diagrams()) &&
                    equal_rows(parallel.factorization_products(), serial.factorization_products()),
                "generation order, shells, reductions or remainders depend on scheduling");
        require(!serial.complete_factorization(2).str().empty() &&
                    !serial.complete_high_energy(2).str().empty(),
                "generated mixed helicity process failed native completion");
        parallel.reduce();
        require(parallel.last_worker_count() == 0, "generated rows were reduced again");
        parallel.generate();
        require(parallel.last_worker_count() == 0 && parallel.diagrams().size() == 6,
                "repeat generation duplicated rows");
        parallel.add_diagram("1");
        parallel.reduce(2);
        require(parallel.diagrams().size() == 7 && parallel.last_worker_count() == 1,
                "manual input appended after generation");
        amplitude gamma({"A.+", "A.+", "A.-", "A.-"}, qed, qf);
        gamma.generate();
        require(gamma.diagrams().empty() && gamma.factorization_products().empty(),
                "absent tree should have empty collections");
        amplitude manual({"m", "m", "m", "m"});
        rejects([&] { manual.generate(); }, "missing generation model accepted");
        amplitude h({"h", "h", "h", "h"}, sm, sf);
        auto before = h.complete_high_energy().str();
        require(h.diagrams().size() == 4 && h.factorization_products().size() == 3 && !before.empty() &&
                    h.last_high_energy().route == "Unchanged",
                "generation to exact model-aware Higgs completion");
        amplitude six_higgs(std::vector<std::string>(6, "h"), sm, sf);
        six_higgs.generate_factorization_products(1);
        std::size_t pair_cuts = 0, triplet_cuts = 0;
        for (const auto& product : six_higgs.factorization_products()) {
            require(product.shells.size() == 1 && product.expression.str() != "0",
                    "six-Higgs factorization requires a nonzero single-cut product");
            const auto n = product.shells.front().legs.size();
            if (n == 2 || n == 4) ++pair_cuts;
            if (n == 3) ++triplet_cuts;
        }
        require(six_higgs.factorization_products().size() == 25 && pair_cuts == 15 && triplet_cuts == 10,
                "six-Higgs factorization needs 15 cubic-by-five and 10 four-by-four channels");
        amplitude only(three, qed);
        only.generate();
        rejects([&] { only.generate_factorization_products(); }, "missing lower-point model accepted");
        require(only.diagrams().size() == 6, "failure mutated existing rows");
        model wrong_scope(models, 4, "another-model");
        rejects([&] { amplitude invalid(three, qed, wrong_scope); },
                "conflicting external model masses were accepted");
        rejects([&] { amplitude invalid({"e", "E", "not-a-particle"}, qed, qf); }, "unknown particle accepted");
        for (const std::string helicity : {"A.+", "A.-"}) {
            const std::vector<std::string> cubic{"e", "E", helicity};
            for (auto reference : {generation_references::automatic, generation_references::physical,
                                   generation_references::keep}) {
                amplitude bare(cubic, qed, qf, reference);
                bare.generate();
                require(bare.diagrams().size() == 1 && bare.factorization_products().empty(),
                        "one three-point vertex with no factorization cuts");
                const auto row = bare.diagrams().front().expression.str();
                auto expected = helicity == "A.+" ? "xFactor[1,2]" : "xTildeFactor[1,2]";
                require(reference == generation_references::keep ? row.find("\"Xi\"") != std::string::npos :
                            (row.find(expected) != std::string::npos && row.find("\"Xi\"") == std::string::npos),
                        "three-point polarization reference convention");
            }
        }
        for (const std::string helicity : {"A.+", "A.-"}) {
            amplitude same_helicity({"e","E",helicity,helicity},qed,qf,generation_references::physical);
            const auto final = same_helicity.complete_high_energy().str();
            require(same_helicity.diagrams().size() == 2 && same_helicity.factorization_products().size() == 2 &&
                    same_helicity.last_high_energy().route == "Unchanged" && final != "0" &&
                    final.find("],Mom[") == std::string::npos && final.find("MomProd[") == std::string::npos &&
                    final.find("PropDen[") != std::string::npos && final.find("\"Xi\"") == std::string::npos,
                    "same-helicity physical-reference generation and both completions");
        }
        std::cout << "Native model-based generation integration tests passed.\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
