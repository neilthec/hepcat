// Compare grouped direct sewing with a separate contraction of every tree.
// The elementary models already include all local inputs needed by these cases.
#include "sewing_model.hpp"
#include "adjoint_mhv.hpp"
#include "high_energy_chart.hpp"
#include "validation_color.hpp"
#include "validation_inventory.hpp"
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

    // Now all four pairings are present. One grouped product of open
    // sums must still give all four closed spinor chains after sewing.
    sewing_reuse_report full;
    sewing_batch complete(a, full);
    const auto m = a.atom("m"), den = a.call("PropDen", {a.call("Mom", {q}), m});
    std::vector<Id> closed;
    for (Id left : {x, y})
        for (Id right : {u, v}) {
            const auto pair = a.mul({left, right});
            if (!complete.collect(pair, {{2, q, m, den, 1}}))
                throw std::runtime_error("Did not collect a complete spin product");
            closed.push_back(sew_spin(a, pair, q, m, 1));
        }
    const auto result = complete.finish();
    if (result != a.add(closed) || full.grouped_summands != 3 || full.distinct_contractions != 1 ||
        a.format(result).find("Upper") != std::string::npos || a.format(result).find("Lower") != std::string::npos)
        throw std::runtime_error("Two-sided grouping changed a pairing or retained an internal spin");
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

    // A signed pair of common left spinor products is collected BEFORE
    // contraction with the right current. The other left product is absent
    // from the second sum, so only one projector may be reused.
    Id x = a.atom("x"), y = a.atom("y"), z = a.atom("z"), minus = a.integer(-1);
    Id ab = a.mul({end(1, "\"Angle\"", true), end(1, "\"Square\"", true)});
    Id cd = a.mul({end(2, "\"Angle\"", true), end(2, "\"Square\"", true)});
    Id ef = a.mul({end(1, "\"Angle\"", true), end(2, "\"Square\"", true)});
    Id right = a.mul({end(3, "\"Angle\"", false), end(3, "\"Square\"", false)});
    Id right_sum = a.add({right, a.mul({end(4, "\"Angle\"", false), end(4, "\"Square\"", false)})});
    Id one = a.add({a.mul({x, ab}), a.mul({minus, y, ab}), a.mul({z, cd})});
    Id two = a.add({a.mul({y, ab}), a.mul({minus, z, ef})});
    Id folded = a.add({a.mul({a.add({x, a.mul({minus, y})}), ab}), a.mul({z, cd})});
    // A prior projection can leave a sum containing BOTH ends of the
    // next cut. Keep the distinct signed weights and the incomplete set
    // of pairs. Only the repeated products should enter the projector.
    const Id other_right = a.mul({end(4, "\"Angle\"", false), end(4, "\"Square\"", false)});
    std::vector<Id> repeated, projected;
    for (auto product : {a.mul({ab, right}), a.mul({ab, other_right}), a.mul({cd, right})}) {
        std::vector<Id> weights;
        for (int i = 0; i < 48; ++i) {
            const Id weight = a.mul({a.integer(i % 2 ? -1 : 1),
                a.atom("w" + std::to_string(product) + "x" + std::to_string(i))});
            weights.push_back(weight);
            repeated.push_back(a.mul({weight, product}));
        }
        projected.push_back(a.mul({a.add(weights), sew_vector_current(a, product, q, m, den)}));
    }
    sewing_reuse_report combined;
    sewing_batch current(a, combined, true);
    if (!current.collect(a.add(repeated), {{2, q, m, den, 2}}) ||
        current.finish() != a.add(projected) || combined.collected_spin_terms != 141)
        throw std::runtime_error("The common two-sided spin products were not collected exactly");

    for (bool separate : {false, true}) {
        sewing_reuse_report shared;
        sewing_batch partial(a, shared, separate);
        if (!partial.collect(a.mul({one, right}), {{2, q, m, den, 2}}) ||
            !partial.collect(a.mul({two, right_sum}), {{2, q, m, den, 2}}))
            throw std::runtime_error("Unexpected fallback on a vector sum");
        const Id expected = a.add({sew_vector_current(a, a.mul({folded, right}), q, m, den),
                                   sew_vector_current(a, a.mul({two, right_sum}), q, m, den)});
        if (partial.finish() != expected || shared.collected_spin_terms != 1 ||
            shared.reused_projectors != 1)
            throw std::runtime_error("Failed to share a partial vector sum with different signed weights");

        // A common right factor also allows collecting across different
        // propagators on the left without changing either pole.
        const Id other = a.parse("PropDen[Mom[Multiparticle[2,3]],m]");
        sewing_reuse_report joined;
        sewing_batch across(a, joined, separate);
        std::vector<Id> plain;
        for (Id term : {a.mul({a.pow(den, -1), ab, right}), a.mul({a.pow(other, -1), cd, right})}) {
            if (!across.collect(term, {{2, q, m, den, 2}}))
                throw std::runtime_error("Unexpected fallback on a shared vector side");
            plain.push_back(sew_vector_current(a, term, q, m, den));
        }
        if (across.finish() != a.add(plain) || joined.grouped_summands != 1)
            throw std::runtime_error("Combining vector subtrees lost an independent propagator");
    }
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
              << reuse.grouped_summands << " grouped summands, " << reuse.collected_spin_terms
              << " collected spin terms, " << reuse.reused_projectors << " reused projectors\n";
    return reuse;
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2)
        throw std::invalid_argument("Supply the constructive models directory");
    incomplete_product();
    vector_products();
    const auto sm=make_sewing_model(model(argv[1], 1, "SM")).blocks;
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
    // The cubic adjoint junction interferes with both orderings on the
    // open fermion line. A cyclic gauge choice for just the junction would
    // spoil both the same-helicity and opposite-helicity amplitudes.
    for (const auto* first : {"G.+", "G.-"})
        for (const auto* second : {"G.+", "G.-"}) {
            const std::vector<std::string> legs{"u", "U", first, second};
            std::size_t count = 0;
            const auto candidate = sew_matched_trees(*blocks, legs, count);
            const auto expected = cuts.retrieve_amplitude(legs);
            identity_check_options check;
            check.seed = 961877;
            check.samples = 64;
            check.color_representations = {3, -3, 8, 8};
            const auto result = expected.check_identity(candidate, check);
            if (count != 3 || !cuts.nonphysical_denominators(legs, candidate).empty() ||
                !result.passed() || result.compared != check.samples)
                throw std::runtime_error("Inconsistent matter and adjoint currents for u,U," +
                                         std::string(first) + "," + second + ". " + result.detail);
        }

    // The cyclic four-point calibration need not simplify term by term.
    // In the certified gauge sector all equal and single-flip trees must
    // instead give literal zero, for either chirality and any ordering.
    for (const std::string same : {"G.+", "G.-"}) {
        for (std::size_t count : {4, 5, 6, 7}) {
            for (std::size_t flip = 0; flip <= count; ++flip) {
                std::vector<std::string> legs(count, same);
                if (flip != count) legs[flip] = same == "G.+" ? "G.-" : "G.+";
                const auto result = sew_adjoint_mhv(sm, legs);
                if (!result || result->plain_text() != "0")
                    throw std::runtime_error("Expected an exact zero in the minimal adjoint sector");
                if (count == 4) {
                    std::size_t trees = 0;
                    if (sew_matched_trees(sm, legs, trees).plain_text() != "0")
                        throw std::runtime_error("Grouped four-point sewing lost a tree zero");
                }
            }
        }
    }

    // In an MHV color ladder the two minority helicities are the ends.
    // Their mutual bracket has already canceled. Check both phase conventions
    // against the lower amplitudes, including a nontrivial permutation.
    for (const std::vector<std::string>& legs : std::vector<std::vector<std::string>>{
             {"G.+", "G.-", "G.-", "G.+"},
             {"G.+", "G.+", "G.+", "G.-", "G.-"},
             {"G.+", "G.+", "G.-", "G.-", "G.-"},
             {"G.-", "G.+", "G.+", "G.-", "G.+", "G.+"},
             {"G.+", "G.-", "G.-", "G.+", "G.-", "G.-"}}) {
        const auto result = sew_adjoint_mhv(*blocks, legs);
        if (!result || !cuts.nonphysical_denominators(legs, *result).empty())
            throw std::runtime_error("Expected an adjoint MHV sum with only physical denominators");
        if (legs.size() <= 5) {
            identity_check_options check;
            check.samples = 4;
            check.seed = 990305;
            check.color_representations.assign(legs.size(), 8);
            if (!cuts.retrieve_amplitude(legs).check_identity(*result, check).passed())
                throw std::runtime_error("Wrong sign, normalization or color in the adjoint MHV sum");
        }
    }
    auto deformed = *blocks;
    deformed.adjoint_contacts.at("G.+") += 1;
    if (sew_adjoint_mhv(deformed, {"G.+", "G.+", "G.+", "G.+", "G.-", "G.-"}) ||
        sew_adjoint_mhv(deformed, {"G.+", "G.+", "G.+", "G.-"}) ||
        sew_adjoint_mhv(*blocks, {"G.+", "G.+", "G.+", "A.-"}) ||
        sew_adjoint_mhv(*blocks, {"G.+", "G.+", "G.-"}) ||
        sew_adjoint_mhv(*blocks, {"G.+", "G.+", "G.+", "G.-", "G.-", "G.-"}) ||
        sew_adjoint_mhv(*blocks, {"G.+", "G.+", "G.+", "G.+", "G.-", "A.-"}))
        throw std::runtime_error("Applied MHV reduction outside the certified gauge sector");

    // The two Higgs bosons can emerge from one scalar self-interaction.
    // It must not disable cancellation of the all-like three-gluon pole.
    // Use the complete four- and five-point catalog for all 3|4 cuts.
    // The 2|5 cuts need only the locations from the elementary sewing trees.
    for (const std::string gluon : {"G.+", "G.-"}) {
        const std::vector<std::string> legs{gluon,gluon,"d","D",gluon,"h","h"};
        auto allowed = validation_detail::model_channel_shells(cuts,legs);
        for (const auto& cut : validation_detail::sewing_channel_shells(blocks->vertices,legs))
            if (cut.legs.size() == 2) allowed.push_back(cut);
        std::size_t count = 0;
        const auto grouped = sew_matched_trees(*blocks,legs,count);
        Algebra a;
        std::vector<Id> masses;
        for (const auto& leg : legs) masses.push_back(a.parse(cuts.particle(leg).mass));
        a.setKinematics(masses,{});
        const auto root = validation_detail::import_expression(a,grouped);
        if (!count || root == a.integer(0) || !validation_detail::nonphysical_factors(a,root,allowed).empty())
            throw std::runtime_error("Scalar spectator disrupted the common adjoint frame for " + gluon);
        const auto reference = sew_matched_trees_explicit(*blocks,legs,count);
        const auto pairs = validation_detail::fundamental_color_projections(a,{8,8,3,-3,8,1,1})
            .independent_components({root,validation_detail::import_expression(a,reference)});
        if (pairs.empty() || !equal_at_external_point(a,pairs,961876,{}))
            throw std::runtime_error("Changed signed scalar spectator amplitude for " + gluon);
    }

    // The three like-helicity adjoints have no four-point residue.
    // Test a charged singlet exchange, two color lines joined by gauge
    // currents, and a colorless fermion pair. In the second case keeping
    // only the root matter port would drop a physical denominator.
    for (const std::vector<std::string>& legs : std::vector<std::vector<std::string>>{
             {"U","d","G.+","G.+","G.+","c","S"},
             {"u","U","G.-","G.-","G.-","d","D"},
             {"ne","Ne","G.+","G.+","G.+","u","U"}}) {
        auto allowed = validation_detail::model_channel_shells(cuts,legs);
        for (const auto& cut : validation_detail::sewing_channel_shells(sm.vertices,legs))
            if (cut.legs.size() == 2) allowed.push_back(cut);
        Algebra a;
        std::vector<Id> masses;
        std::vector<int> colors;
        for (const auto& leg : legs) {
            const auto& part = sm.vertices.particle(leg);
            masses.push_back(a.parse(part.mass));
            colors.push_back(part.color == 3 && leg == part.antiname ? -3 : part.color);
        }
        a.setKinematics(masses,{});
        std::size_t count = 0;
        const auto grouped = sew_matched_trees(sm,legs,count);
        const auto root = validation_detail::import_expression(a,grouped);
        if (!count || root == a.integer(0) || !validation_detail::nonphysical_factors(a,root,allowed).empty())
            throw std::runtime_error("Extra matter line left an unphysical adjoint denominator");
        const auto reference = sew_matched_trees_explicit(sm,legs,count);
        const auto pairs = validation_detail::fundamental_color_projections(a,colors)
            .independent_components({root,validation_detail::import_expression(a,reference)});
        if (pairs.empty() || !equal_at_external_point(a,pairs,7126160,{}))
            throw std::runtime_error("Changed signed amplitude with two matter lines");
    }

    // Homogeneous branches, a contact spanning the split and a mixture
    // of direct emissions and gluon currents on a massive fermion line.
    for (const std::vector<std::string>& legs : std::vector<std::vector<std::string>>{
             {"G.+","G.+","G.+","G.-","G.-","G.-"},
             {"G.-","G.+","G.-","G.+","G.-","G.+"},
             {"b","B","G.+","G.+","G.+","G.-"},
             {"b","B","G.-","G.-","G.-","G.-"},
             {"u","U","Z","G.+","G.+","G.+"},
             {"d","D","G.-","G.-","G.-"},
             {"G.+","c","C","G.+","G.+"}}) {
        std::size_t count = 0;
        const auto result = sew_matched_trees(*blocks,legs,count);
        if (!count || !result.complexity() || !cuts.nonphysical_denominators(legs,result).empty())
            throw std::runtime_error("A vanishing adjoint channel survived sewing");
        if (legs.front() == "G.+" && legs.size() == 6) {
            // Check the bridge and its contact term against the ungrouped
            // trees. A spanning set avoids enumerating 8^6 color values.
            const auto reference = sew_matched_trees_explicit(*blocks,legs,count);
            Algebra a;
            a.setKinematics(std::vector<Id>(legs.size(),a.integer(0)),{});
            const std::vector<Id> roots{validation_detail::import_expression(a,reference),
                                        validation_detail::import_expression(a,result)};
            const auto pairs = validation_detail::fundamental_color_projections(a,std::vector<int>(6,8))
                                   .independent_components(roots);
            if (pairs.empty() || !equal_at_external_point(a,pairs,961820,{}))
                throw std::runtime_error("Wrong mixed-helicity adjoint bridge or contact");
        }
        if (legs.size() == 5 || legs[2] == "Z") {
            const auto reference = legs.size()==5 ? cuts.retrieve_amplitude(legs)
                                                   : sew_matched_trees_explicit(*blocks,legs,count);
            identity_check_options check;
            check.samples = 4;
            check.seed = 961820;
            for (const auto& leg : legs) {
                const auto& part = cuts.particle(leg);
                check.color_representations.push_back(part.color==3 && leg==part.antiname ? -3:part.color);
            }
            const auto report = reference.check_identity(result,check);
            if (!report.passed()) throw std::runtime_error("Wrong signed adjoint current: "+report.detail);
        }
    }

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
