#include "qed_loop_plan.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace hepcat::qed_loop;
using states = std::vector<leg>;
constexpr leg e = leg::electron, p = leg::positron, a = leg::photon;
constexpr edge f = edge::forward, b = edge::backward, g = edge::photon;

void check(bool test, const std::string& message) {
    if (!test) throw std::runtime_error(message);
}
template<class F> void invalid(F test) {
    try { test(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("Expected rejection of invalid cycle input");
}

using histogram = std::array<unsigned,7>;
unsigned factorial(unsigned n) {
    unsigned value = 1;
    for (unsigned j = 2; j <= n; ++j) value *= j;
    return value;
}

// Independent count. Assign each leg to every possible labelled box and
// divide by the number of names for the boxes. With r source and r sink
// trees and h neutral trees there are r! pairings. Arrange the resulting r
// oriented electron paths around one cycle in 2^(r-1) (r-1)! ways and
// distribute the h labelled neutral trees along the paths in (h+r-1)!/(r-1)!
// ways. With no such paths there is a closed charged loop instead.
histogram independent(const states& legs, bool amputate) {
    histogram counts{};
    for (unsigned n = 2; n <= legs.size(); ++n) {
        unsigned end = 1;
        for (unsigned j = 0; j < legs.size(); ++j) end *= n;
        for (unsigned id = 0; id < end; ++id) {
            unsigned index = id, size[6]{}, charged[6]{};
            int net[6]{};
            for (const auto x:legs) {
                unsigned j = index%n;
                index /= n;
                ++size[j];
                charged[j] += x != a;
                net[j] += x == e ? 1 : x == p ? -1 : 0;
            }
            unsigned r = 0;
            bool valid = true;
            for (unsigned j = 0; j < n; ++j) {
                if (!size[j] || (!charged[j] && size[j] > 1) || net[j] < -1 || net[j] > 1)
                    valid = false;
                if (amputate && legs.size() > 2 && n == 2 && size[j] == 1) valid = false;
                r += net[j] == 1;
            }
            if (!valid) continue;
            if (r) counts[n] += factorial(r)*(1u << (r-1))*factorial(n-r-1);
            else if (!(n%2)) counts[n] += factorial(n-1);
        }
        check(counts[n]%factorial(n)==0,"Nonintegral independent count");
        counts[n] /= factorial(n);
    }
    return counts;
}

cycle reverse(const cycle& c) {
    cycle out;
    for (unsigned i = 0; i < c.blocks.size(); ++i) {
        const auto j = c.blocks.size()-i-1;
        out.blocks.push_back(c.blocks[(j+1)%c.blocks.size()]);
        out.links.push_back(c.links[j] == f ? b : c.links[j] == b ? f : g);
    }
    return out;
}

std::vector<mask> key(const cycle& c) {
    std::vector<mask> result = c.blocks;
    for (auto link:c.links) result.push_back(static_cast<mask>(link));
    return result;
}

void inventory(const states& legs, unsigned expected, bool amputate) {
    histogram counts{};
    std::set<std::vector<mask>> unique;
    for_each_cycle(legs, [&](const cycle& c){
        check(c.blocks.front()&1, "Missing fixed starting leg");
        const auto n = c.blocks.size();
        check(n >= 2 && n <= legs.size() && n == c.links.size(), "Invalid cycle length");
        ++counts[n];
        const auto other = reverse(c);
        check(unique.insert(std::min(key(c),key(other))).second, "Duplicate labelled cycle");
        const int sign = fermion_sign(c,legs);
        check(sign == fermion_sign(other,legs), "Sign changed on reversing cycle traversal");
        unsigned photons = 0;
        for (unsigned i = 0; i < n; ++i) {
            const auto before = c.links[(i+n-1)%n], after = c.links[i];
            const auto block = block_type(legs,c.blocks[i]);
            photons += after == g;
            check((before == f)+(after == b)+(block == e) == 1, "Missing incoming electron");
            check((before == b)+(after == f)+(block == p) == 1, "Missing outgoing electron");
            check((before == g)+(after == g)+(block == a) == 1, "Missing photon");
        }
        if (!photons) check(!(n%2), "Odd charged trace");
        if (n == 2 && photons) check(c.links.back()==g, "Bubble photon not canonical");
    },amputate);
    check(counts == independent(legs,amputate), "Cycle histogram disagrees with path count");
    check(unique.size()==expected, "Incorrect cycle total");
}

void signs() {
    const states four{e,p,e,p};
    check(fermion_sign({{1,2,4,8},{f,g,f,g}},four)==1,"Direct pairing");
    check(fermion_sign({{1,2,4,8},{g,b,g,b}},four)==-1,"Exchange pairing");
    check(fermion_sign({{13,2},{f,g}},four)==-1,"Last excess source");
    check(fermion_sign({{1,14},{f,g}},four)==-1,"Last excess sink");
    check(fermion_sign({{9,6},{f,f}},four)==-1,"No extra sign for closed charged loop");
    check(fermion_sign({{3,12},{f,f}},four)==1,"Balanced pairing");
    // The electron paths here both pass through a neutral block, one in
    // each direction. The matching changes sign when the sinks switch.
    const states six{e,p,e,p,a,a};
    check(fermion_sign({{1,16,2,8,32,4},{f,f,g,b,b,g}},six)==1,"Two charged paths");
    check(fermion_sign({{1,16,8,2,32,4},{f,f,g,b,b,g}},six)==-1,"Two paths exchanged");
}

void boundaries() {
    invalid([]{block_type({e,p},0);});
    invalid([]{block_type({e,p},4);});
    invalid([]{block_type({a,a},3);});
    invalid([]{block_type({e,e},3);});
    invalid([]{fermion_sign({{1,2},{f,f}},{e,p});});
    invalid([]{fermion_sign({{1,1},{f,f}},{a,a});});
    invalid([]{fermion_sign({{1,2},{f,g}},{e,p,a});});
    invalid([]{for_each_cycle(states(65,a),[](const cycle&){});});
    for (const auto& x:std::vector<states>{{},{a},{p,e,e},{p,p},{e,a}})
        for_each_cycle(x,[](const cycle&){throw std::runtime_error("Unphysical input emitted");});

    // A callback may stop the traversal before the remaining 63! orders.
    struct stop {};
    const states many(64,a);
    check(block_type(many,mask{1}<<63)==a,"Last bit of a full-width mask");
    try {
        for_each_cycle(many,[&](const cycle& c){
            check(c.blocks.size()==64 && fermion_sign(c,many)==1,"Full-width cycle");
            throw stop{};
        });
    } catch (const stop&) { return; }
    throw std::runtime_error("Did not stream first 64-leg cycle");
}

} // namespace

int main() try {
    // Columns give increasing numbers of pairs, starting at zero.
    const unsigned totals[][4]={{1,1},{0,1},{6,8,10},{0,42,56},{120,190,316,291}};
    for (unsigned n=2; n<=6; ++n) {
        for (unsigned pairs=0; pairs<=n/2; ++pairs) {
            states legs(n-2*pairs,a);
            legs.insert(legs.end(),pairs,e);
            legs.insert(legs.end(),pairs,p);
            const auto count=totals[n-2][pairs];
            inventory(legs,count,true);
            inventory(legs,count+((pairs && n>2)?n:0),false);
            std::reverse(legs.begin(),legs.end());
            inventory(legs,count,true);
        }
    }
    signs();
    boundaries();
    std::cout << "QED cycle counts and fermion signs passed through six points.\n";
    return 0;
} catch(const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
