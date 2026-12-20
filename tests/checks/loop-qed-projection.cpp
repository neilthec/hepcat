// Project the general sewing planner onto the elementary QED model.
// The independent QED planner groups all trees with the same external labels.
#include "loop_sewing.hpp"
#include "qed_loop_plan.hpp"

#include <algorithm>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
namespace q = hepcat::qed_loop;
namespace s = hepcat::loop_sewing;
using states = std::vector<q::leg>;
using key = std::vector<std::pair<q::mask, q::edge>>;
using counts = std::pair<unsigned, unsigned>; // positive and negative, including loop sign
constexpr auto e = q::leg::electron, p = q::leg::positron, a = q::leg::photon;
constexpr auto f = q::edge::forward, b = q::edge::backward, g = q::edge::photon;

void check(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

// Both planners anchor at leg zero. Traversing backwards moves the incoming
// link to the outgoing slot and conjugates it. This also handles bubbles.
key canonical(const q::cycle& c) {
    const auto n = c.blocks.size();
    check(n >= 2 && (c.blocks.front() & 1), "Missing QED cycle anchor");
    key direct, reverse;
    for (std::size_t i = 0; i < n; ++i) {
        direct.emplace_back(c.blocks[i], c.links[i]);
        const auto j = n - 1 - i;
        const auto link = c.links[j];
        reverse.emplace_back(c.blocks[(j+1)%n], link == f ? b : link == b ? f : g);
    }
    return std::min(direct, reverse);
}

q::cycle project(const s::cycle& loop) {
    q::cycle result;
    check(loop.symmetry_divisor == 1, "Unexpected QED symmetry factor");
    for (const auto& corner : loop.corners) {
        check(corner.attachment.children.size() == 1, "Expected cubic QED join");
        result.blocks.push_back(corner.leaves);
        const auto& line = corner.next;
        check(line == "e" || line == "E" || line == "A.+" || line == "A.-",
              "Unknown QED species " + line);
        result.links.push_back(line == "e" ? f : line == "E" ? b : g);
    }
    const bool closed = std::find(result.links.begin(), result.links.end(), g) == result.links.end();
    check(closed == loop.closed_fermion, "Charged loop misidentified");
    return result;
}

// Complete each attached tree by adding its open end. For r charged pairs
// and h photons, each of the r! pairings has (3r+h-3)!/(2r-1)! trees.
// For r >= 2, sum over labelled trees on r fermion lines. A line of
// degree d admits d! orderings, and the Pruefer sequence uses it d-1 times.
// This gives (r-2)! [x^(r-2)] (1-x)^(-2r) at h=0. Each further photon
// can enter any of the 3r-2+h current slots. For r=1 this just gives h!.
counts expanded_counts(const q::cycle& c, const states& legs) {
    unsigned total = 1;
    bool both_signs = false;
    for (auto block : c.blocks) {
        if (!(block & (block-1))) continue;
        unsigned r = 0, h = 0;
        auto add = [&](q::leg field) { r += field == e; h += field == a; };
        for (unsigned i = 0; i < legs.size(); ++i)
            if (block & (q::mask{1} << i)) add(legs[i]);
        auto root = q::block_type(legs, block);
        add(root == e ? p : root == p ? e : a);
        check(r > 0, "Composite tree without charge");
        for (unsigned k = 2; k <= r; ++k) total *= k;
        for (unsigned k = 2*r; k <= 3*r+h-3; ++k) total *= k;
        both_signs |= r >= 2;
    }
    // Exchanging two sinks within one tree reverses the global pairing.
    // Otherwise the grouped sign is already the exact sign of every term.
    if (both_signs) return {total/2, total/2};
    const bool closed = std::find(c.links.begin(), c.links.end(), g) == c.links.end();
    const int sign = q::fermion_sign(c, legs) * (closed ? -1 : 1);
    return sign == 1 ? counts{total,0} : counts{0,total};
}

void compare(const s::planner& builder, const states& legs, bool amputate) {
    s::species names;
    std::string label;
    for (auto leg : legs) {
        names.push_back(leg == e ? "e" : leg == p ? "E" : names.size()%2 ? "A.-" : "A.+");
        label += names.back() + " ";
    }
    label += amputate ? "(amputated)" : "(unamputated)";
    std::map<key, counts> expected, expanded;
    std::set<key> grouped;
    q::for_each_cycle(legs, [&](const q::cycle& c) {
        check(expected.emplace(canonical(c), expanded_counts(c, legs)).second,
              "Duplicate reference cycle " + label);
    }, amputate);

    // Only the QED projection cancels odd closed vector loops. Require the
    // general planner to keep both orientations before that cancellation.
    s::options options;
    options.amputate_external = amputate;
    unsigned odd = 0;
    check(builder.for_each_cycle(names, [&](const s::cycle& loop) {
        const auto c = project(loop);
        q::fermion_sign(c, legs); // checks conservation, coverage and nonoverlap
        if (loop.closed_fermion && c.blocks.size()%2) { ++odd; return true; }
        const auto k = canonical(c);
        check(expected.count(k) && grouped.insert(k).second, "Unexpected or repeated cycle " + label);
        return true;
    }, options), "Cycle traversal stopped " + label);
    check(grouped.size() == expected.size(), "Missing cycle " + label);
    if (legs == states(3, a)) check(odd == 2, "Missing photon triangle orientation");

    check(builder.for_each_configuration(names, [&](const s::configuration& term) {
        const auto c = project(term.loop);
        if (term.loop.closed_fermion && c.blocks.size()%2) return true;
        auto lines = term.endpoints;
        std::sort(lines.begin(), lines.end());
        check(lines.size() == std::size_t(std::count(legs.begin(), legs.end(), e)),
              "Missing charged endpoints " + label);
        int parity = 1;
        for (std::size_t i = 0; i < lines.size(); ++i) {
            check(legs.at(lines[i].first) == e && legs.at(lines[i].second) == p,
                  "Incorrect fermion orientation " + label);
            for (std::size_t j = 0; j < i; ++j) {
                check(lines[j].first != lines[i].first && lines[j].second != lines[i].second,
                      "Repeated charged endpoint " + label);
                if (lines[j].second > lines[i].second) parity = -parity;
            }
        }
        check(term.exchange_sign == parity, "Incorrect pairing parity " + label);
        auto& count = expanded[canonical(c)];
        if (term.sign() == 1) ++count.first; else ++count.second;
        return true;
    }, options), "Term traversal stopped " + label);
    check(expanded == expected, "Signed tree multiplicities differ " + label);
}
} // namespace

int main(int argc, char** argv) try {
    check(argc == 2, "Expected the models directory");
    hepcat::model qed(argv[1], 3, "QED", 4);
    s::planner builder(qed);
    for (unsigned n = 2; n <= 6; ++n) {
        for (unsigned pairs = 0; pairs <= n/2; ++pairs) {
            states legs(n-2*pairs, a);
            legs.insert(legs.end(), pairs, e);
            legs.insert(legs.end(), pairs, p);
            for (bool amputate : {false, true}) {
                compare(builder, legs, amputate);
                std::reverse(legs.begin(), legs.end());
                compare(builder, legs, amputate);
                std::reverse(legs.begin(), legs.end());
            }
        }
    }
    std::cout << "QED cycles and signed tree multiplicities agree through six points.\n";
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
