// Compare grouped direct sewing with a separate contraction of every tree.
// The elementary models already include all local inputs needed by these cases.
#include "sewing_blocks.hpp"
#include "sewing_reuse.hpp"
#include "generation_spin.hpp"

#include <iostream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::generation;

namespace {
void incomplete_product() {
    // Only AC - AD + BC occurs, so sewing (A+B)(C-D) would invent -BD.
    // A further AC shares the momentum, but has another internal mass.
    Algebra a;
    const Id q = a.parse("Multiparticle[1,2]");
    const auto end = [&](bool left, const char* chirality) {
        Id kind = a.atom("\"Spin\""), hand = a.atom(chirality);
        Id outer = a.call("Spinor", {kind, hand, a.integer(left ? 1 : 3)});
        Id inner = a.call("Spinor", {kind, a.atom(left ? "\"Upper\"" : "\"Lower\""), hand,
                                     q, a.integer(1)});
        return left ? a.call("SpinorChain", {outer, inner}) : a.call("SpinorChain", {inner, outer});
    };
    auto x = end(true, "\"Angle\""), y = end(true, "\"Square\"");
    auto u = end(false, "\"Angle\""), v = end(false, "\"Square\"");
    sewing_reuse_report report;
    sewing_batch batch(a, report);
    std::vector<Id> reference;
    auto include = [&](Id left, Id right, int sign, Id mass) {
        Id den = a.call("PropDen", {a.call("Mom", {q}), mass});
        Id word = a.mul({a.integer(sign), left, right});
        if (!batch.collect(word, {{2, q, mass, den, 1}}))
            throw std::runtime_error("Unexpected fallback on an open spinor pair");
        reference.push_back(sew_spin(a, word, q, mass, 1));
    };
    include(x, u, 1, a.atom("m"));
    include(x, v, -1, a.atom("m"));
    include(y, u, 1, a.atom("m"));
    include(x, u, 1, a.atom("other"));
    if (batch.finish() != a.add(reference) || report.grouped_summands != 1)
        throw std::runtime_error("Changed a signed term, conflated masses or filled a missing permutation");
}

void vector_products() {
    // Two distinct open vector currents share the same projector, first
    // with spectator x and then with spectator y. Each product must stay
    // available to the numerical spin sum after the cache lookup.
    Algebra a;
    const Id q = a.parse("Multiparticle[1,2]"), m = a.atom("m");
    const Id den = a.call("PropDen", {a.call("Mom", {q}), m});
    auto end = [&](int leg, const char* hand, bool left) {
        const Id kind = a.atom("\"Spin\""), h = a.atom(hand);
        const Id external = a.call("Spinor", {kind, h, a.integer(leg)});
        const Id internal = a.call("Spinor", {kind, a.atom(left ? "\"Upper\"" : "\"Lower\""), h,
                                              q, a.integer(1)});
        return left ? a.call("SpinorChain", {external, internal})
                    : a.call("SpinorChain", {internal, external});
    };
    const Id left = a.add({end(1, "\"Angle\"", true), end(2, "\"Angle\"", true)});
    const Id active = a.mul({left, end(1, "\"Square\"", true), end(3, "\"Angle\"", false),
                             end(3, "\"Square\"", false)});
    sewing_reuse_report report;
    sewing_batch batch(a, report, true);
    std::vector<Id> reference;
    for (Id coefficient : {a.atom("x"), a.atom("y")}) {
        Id term = a.mul({coefficient, active});
        if (!batch.collect(term, {{2, q, m, den, 2}}))
            throw std::runtime_error("Expected a shareable massive-vector product");
        reference.push_back(sew_vector_current(a, term, q, m, den));
    }
    if (batch.finish() != a.add(reference) || report.distinct_contractions != 1 ||
        report.reused_contractions != 1)
        throw std::runtime_error("Vector caching changed the separate weighted products");
}

sewing_reuse_report compare(const matched_vertices& blocks, const std::vector<std::string>& legs,
                            std::size_t expected_trees) {
    std::string label;
    std::vector<std::string> masses;
    identity_check_options probe;
    probe.samples = 5;
    probe.seed = 551148;
    for (const auto& leg : legs) {
        const auto& p = blocks.vertices.particle(leg);
        label += (label.empty() ? "" : ",") + leg;
        masses.push_back(p.mass);
        probe.color_representations.push_back(p.color == 3 && leg == p.antiname ? -3 : p.color);
    }

    std::size_t explicit_count = 0, grouped_count = 0;
    sewing_reuse_report reuse;
    const auto reference = sew_matched_trees_explicit(blocks, legs, explicit_count);
    const auto grouped = sew_matched_trees(blocks, legs, grouped_count, &reuse);
    if (explicit_count != expected_trees || grouped_count != explicit_count || reuse.inputs != grouped_count)
        throw std::runtime_error(label + " lost or duplicated a tree");

    // Keep all external spinors coherent and all internal lines off their poles.
    // A vanishing reference would make the agreement test inconclusive.
    const auto signed_check = reference.check_identity(grouped, probe);
    if (!signed_check.passed() || signed_check.compared != probe.samples)
        throw std::runtime_error(label + " failed the signed comparison. " + signed_check.detail);
    if (reference.check_identity(amp_expression("0", masses), probe).status !=
        identity_check_status::mismatch)
        throw std::runtime_error(label + " has no verified nonzero sample");

    std::cout << label << "  " << grouped_count << " trees, " << reuse.distinct_contractions
              << " distinct contractions, " << reuse.reused_contractions << " reused, "
              << reuse.grouped_summands << " grouped summands\n";
    return reuse;
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2)
        throw std::invalid_argument("Supply the constructive models directory");
    incomplete_product();
    vector_products();
    const matched_vertices sm{model(argv[1], 1, "SM"), 0, {}, {}};
    const matched_vertices qed{model(argv[1], 3, "QED"), 0, {}, {}};

    // Cubic and quartic scalar vertices, massive vector exchange and the
    // relative sign of charged and neutral quark pairings in every color.
    compare(sm, {"h", "h", "h", "h", "h", "h"}, 220);
    const auto vectors = compare(sm, {"Z", "Z", "h", "h", "h"}, 25);
    const auto colored = compare(sm, {"u", "U", "d", "D", "h"}, 23);
    const auto quarks = compare(sm, {"t", "T", "Z", "Z", "Z", "G.+"}, 48);
    if (!vectors.reused_contractions || !colored.grouped_summands || !quarks.reused_contractions)
        throw std::runtime_error("Expected reuse on both vector and fermion lines in the SM");

    // A massive spectator need not couple to the emitted vector. Exercise
    // both photon helicities with a neutral spectator and both gluon
    // helicities with a color singlet first. The two-gluon case also needs
    // the matched adjoint current for the gluon self-interaction.
    const auto blocks = match_vector_blocks(model(argv[1], 1, "SM", 3), model(argv[1], 2, "SM", 4));
    if (!blocks || blocks->adjoint_contacts.empty())
        throw std::runtime_error("Missing matched adjoint current");
    const model cuts(argv[1], 2, "SM", 5);
    for (const std::vector<std::string>& legs : std::vector<std::vector<std::string>>{
             {"Z", "e", "E", "A.+", "h"}, {"Z", "e", "E", "A.-", "h"},
             {"e", "E", "u", "U", "G.+"}, {"e", "E", "u", "U", "G.-"},
             {"e", "E", "u", "U", "G.+", "G.-"}}) {
        std::size_t count = 0;
        const auto result = sew_matched_trees(*blocks, legs, count);
        const auto extra = cuts.nonphysical_denominators(legs, result);
        if (!count || result.complexity() == 0 || !extra.empty())
            throw std::runtime_error("Expected a nonzero amplitude with a physical reference for " +
                                     legs[0] + ",...," + legs.back() +
                                     (extra.empty() ? "" : " found " + extra.front()));
    }

    // Exchange of identical fermions and all permutations of four photons.
    compare(qed, {"e", "E", "E", "e", "A.+"}, 8);
    const auto photons = compare(qed, {"e", "E", "A.+", "A.+", "A.-", "A.-"}, 24);
    if (!photons.reused_contractions || !photons.grouped_summands ||
        photons.distinct_contractions + photons.reused_contractions + photons.grouped_summands != 3 * 24)
        throw std::runtime_error("Expected three internal spin sums per four-photon ordering");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
