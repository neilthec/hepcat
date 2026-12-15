#pragma once
#include "reduce.hpp"
#include <algorithm>
#include <array>
#include <numeric>
#include <utility>

namespace hepcat::spinas_detail {

// The coefficient vector must refer to the same real color metric in
// both rows. A missing or incompatible basis is marked by an empty row.
struct helicity_terms {
    std::vector<Id> coefficients;
    std::vector<int> permutation;  // source leg -> zero-based exported leg
};

namespace helicity_proof {
struct unsupported {};

// Use a scratch arena for an exact structural comparison, never a fingerprint
// alone. Pull a sign out of each sum/product so that an overall minus sign
// inside a factored sewing is harmless. No distributive expansion.
struct word {
    Id body;
    bool minus = false;
    bool operator<(word b) const {
        return body != b.body ? body < b.body : minus < b.minus;
    }
};
struct normalizer {
    const Algebra& tree;
    Algebra& arena;
    const std::vector<int>& perm;
    const std::vector<int>& ranks;
    const std::array<std::size_t,2>& incoming;
    bool flip;
    std::unordered_map<Id,word> memo;

    static std::string head(const Node& n) { return n.head.substr(n.head.rfind('`') + 1); }
    int mapped(Id i) const {
        const int leg = tree.leg(i);
        if (!leg || static_cast<std::size_t>(leg) > perm.size()) throw unsupported{};
        return perm[leg - 1];
    }
    Id signed_id(word t) { return t.minus ? arena.raw("negative",{t.body}) : t.body; }
    Id momentum(Id id) {
        const auto& n = tree.node(id);
        auto h = head(n);
        if (h=="Mom" && n.args.size()==1) return momentum(n.args[0]);
        if (h=="Plus" || h=="Multiparticle" || h=="Times") {
            std::vector<Id> args;
            for (auto x : n.args) {
                mpq_class q;
                if (h=="Times" && tree.number(x,q)) args.push_back(arena.exact(q));
                else args.push_back(momentum(x));
            }
            std::sort(args.begin(),args.end());
            return arena.raw(h=="Times" ? "scaled" : "sumP",std::move(args));
        }
        return arena.raw("leg",{arena.integer(mapped(id))});
    }

    Id endpoint(Id id, bool& minus) {
        const auto& n = tree.node(id);
        if (head(n)!="Spinor" || n.args.size()<3) throw unsupported{};
        const auto& kind = tree.node(n.args[0]).head;
        const bool massive = kind=="\"Spin\"";
        if (!massive && kind!="\"Helicity\"") throw unsupported{};
        const auto& index = tree.node(n.args[1]).head;
        const bool lower = index=="\"Lower\"";
        const std::size_t side = lower || index=="\"Upper\"" ? 2 : 1;
        if (n.args.size()<side+2) throw unsupported{};
        const auto& chirality = tree.node(n.args[side]).head;
        const bool angle = chirality=="\"Angle\"";
        if (!angle && chirality!="\"Square\"") throw unsupported{};
        const auto i = static_cast<std::size_t>(mapped(n.args[side+1]));
        if (!ranks.empty() && massive != (ranks[i] != 0)) throw unsupported{};
        if (flip) {
            // Conjugation interchanges bra and ket. In SPINAS, after
            // reversing a massive spin s = +/-1, the endpoint phase is
            // -s for angle and s for square. The product of s over all
            // massive slots is common to every monomial of a fixed spin
            // projection. Reversal permutes these projections bijectively.
            if (massive && angle) minus = !minus;
            // Crossing supplies one further sign per outgoing endpoint
            // because only the angle spinor changes sign.
            if (i!=incoming[0] && i!=incoming[1]) minus = !minus;
        }
        return arena.raw("endpoint",{arena.integer(i),arena.integer(angle!=flip),
                                     arena.integer(massive),arena.integer(lower)});
    }
    word chain(const Node& n) {
        if (n.args.size()<2) throw unsupported{};
        std::vector<Id> w;
        bool minus = false;
        w.push_back(endpoint(n.args.front(),minus));
        for (std::size_t j=1; j+1<n.args.size(); ++j) w.push_back(momentum(n.args[j]));
        w.push_back(endpoint(n.args.back(),minus));
        // Reversal of a chain with k insertions gives (-1)^(k+1).
        // A palindromic even chain is its own negative. Equal massive
        // slots here are projected symmetrically in every spin component.
        if (w.size()%2==0 && std::equal(w.begin(),w.end(),w.rbegin())) return {arena.integer(0)};
        if (flip && w.size()%2==0) minus = !minus;
        if (std::lexicographical_compare(w.rbegin(),w.rend(),w.begin(),w.end())) {
            std::reverse(w.begin(),w.end());
            if (w.size()%2==0) minus = !minus;
        }
        return {arena.raw("chain",std::move(w)),minus};
    }
    word combine(const Node& n, bool sum) {
        std::vector<word> terms;
        bool minus = false;
        for (Id arg : n.args) {
            auto t = visit(arg);
            if (t.body==arena.integer(0)) {
                if (!sum) return {t.body};
                continue;
            }
            if (!sum) {
                minus ^= t.minus;
                if (t.body==arena.integer(1)) continue;
                t.minus = false;
            }
            terms.push_back(t);
        }
        std::sort(terms.begin(),terms.end());
        // Identical chains written in opposite directions often leave
        // an exact zero inside a large factored expression.
        if (sum) {
            std::size_t kept = 0;
            for (const auto t : terms) {
                if (kept && terms[kept-1].body==t.body && terms[kept-1].minus!=t.minus) --kept;
                else terms[kept++]=t;
            }
            terms.resize(kept);
        }
        if (terms.empty()) return {arena.integer(sum ? 0 : 1),minus};
        if (sum) minus = terms.front().minus;
        if (terms.size()==1) return {terms[0].body,minus};
        std::vector<Id> args;
        for (auto t : terms) {
            if (sum) t.minus ^= minus;
            args.push_back(signed_id(t));
        }
        if (!sum) return {arena.mul(std::move(args)),minus};
        return {arena.raw("sum",std::move(args)),minus};
    }
    word normalize(Id id) {
        const auto& n = tree.node(id);
        auto h = head(n);
        mpq_class q;
        if (tree.number(id,q)) return {arena.exact(abs(q)),q<0};
        if (h=="SpinorChain") return chain(n);
        if (h=="Plus" || h=="Times") return combine(n,h=="Plus");
        if (h=="Power" && n.args.size()==2 && tree.number(n.args[1],q)) {
            const auto t = visit(n.args[0]);
            if (q.get_den()!=1) {
                mpq_class base;
                if (!tree.number(n.args[0],base) || base<=0) throw unsupported{};
            }
            return {arena.raw("power",{t.body,arena.exact(q)}),t.minus && q.get_num()%2!=0};
        }
        if (h=="Sqrt" && n.args.size()==1 && tree.number(n.args.front(),q) && q>=0)
            return {arena.raw("root",{arena.exact(q)})};
        if (h=="ModelParameter" && !n.args.empty() && tree.node(n.args.back()).head=="\"Real\"")
            return {arena.raw("par",{arena.integer(id)})};
        if (h=="Pi") return {arena.atom("pi")};
        if (h=="I") return {arena.atom("imaginary"),flip};
        if (h=="Mass" && n.args.size()==1) return {arena.raw(h,{arena.integer(mapped(n.args[0]))})};
        if (h=="SpinorTrace") {
            // Hermitian momentum matrices reverse under adjoint. Rotating
            // by one slot restores the starting chirality of the trace.
            // Even rotations and reversal preserve the chiral trace.
            if (n.args.empty() || n.args.size()%2 || n.args.size()>32) throw unsupported{};
            std::vector<Id> w;
            for (auto arg : n.args) w.push_back(momentum(arg));
            if (flip) std::rotate(w.begin(),w.begin()+1,w.end());
            auto first = w;
            for (int direction=0; direction<2; ++direction) {
                std::reverse(w.begin(),w.end());
                for (std::size_t j=0; j<w.size(); j+=2) {
                    first = std::min(first,w);
                    std::rotate(w.begin(),w.begin()+2,w.end());
                }
            }
            return {arena.raw(h,std::move(first))};
        }
        if (h=="MomProd" || h=="Mandelstahm") {
            std::vector<Id> args;
            for (auto arg : n.args) args.push_back(momentum(arg));
            std::sort(args.begin(),args.end());
            return {arena.raw(h,std::move(args))};
        }
        if (h=="PropDen" && (n.args.size()==2 || n.args.size()==3)) {
            std::vector<Id> args{momentum(n.args[0])};
            for (std::size_t i=1; i<n.args.size(); ++i)
                args.push_back(signed_id(visit(n.args[i])));
            return {arena.raw(h,std::move(args))};
        }
        throw unsupported{};
    }
    word visit(Id id) {
        if (auto found=memo.find(id); found!=memo.end()) return found->second;
        if (arena.size()>262144) throw unsupported{};
        auto value = normalize(id);
        memo.emplace(id,value);
        return value;
    }
};

// Different choices of common factors can hide conjugation. Cancel equal
// terms first and distribute one sum per surviving product per pass. The
// scratch algebra collects exact rationals. Chains, denominators and powers
// remain opaque. Never change the expression used to evaluate a helicity.
inline bool cancels(Algebra& a, Id x, Id y, bool opposite, std::size_t& budget) {
    const auto minus = a.integer(-1);
    Id residual = a.add({x, opposite ? y : a.mul({minus,y})});
    for (unsigned pass = 0; pass < 16; ++pass) {
        if (residual == a.integer(0)) return true;
        bool changed = false;
        std::vector<Id> next;
        auto distribute = [&](Id term) {
            if (!budget) throw unsupported{};
            --budget;
            std::vector<Id> factors;
            if (a.node(term).head == "Times") factors = a.node(term).args;
            else factors.push_back(term);
            auto slot = std::find_if(factors.begin(), factors.end(),
                                     [&](Id v) { return a.node(v).head == "sum"; });
            if (slot == factors.end()) {
                next.push_back(term);
                return;
            }
            const auto& terms = a.node(*slot).args;
            if (terms.size() > budget || factors.size() > 64) throw unsupported{};
            budget -= terms.size();
            changed = true;
            for (auto arg : terms) {
                const auto& child = a.node(arg);
                *slot = child.head == "negative" ? a.mul({minus,child.args.front()}) : arg;
                next.push_back(a.mul(factors));
            }
        };
        const auto& n = a.node(residual);
        if (n.head == "Plus") {
            for (auto term : n.args) distribute(term);
        } else distribute(residual);
        if (!changed) return false;
        residual = a.add(std::move(next));
    }
    return residual == a.integer(0);
}

inline bool paired(const Algebra& tree, const helicity_terms& left, const helicity_terms& right,
                   const std::vector<int>& ranks, const std::array<std::size_t,2>& incoming,
                   std::size_t& budget) {
    if (left.coefficients.empty() || left.coefficients.size()!=right.coefficients.size()) return false;
    Algebra arena;
    normalizer l{tree,arena,left.permutation,ranks,incoming,true,{}};
    normalizer r{tree,arena,right.permutation,ranks,incoming,false,{}};
    std::optional<bool> minus;
    try {
        for (std::size_t i=0; i<left.coefficients.size(); ++i) {
            const auto x = l.visit(left.coefficients[i]), y = r.visit(right.coefficients[i]);
            if (x.body==y.body && x.body==arena.integer(0)) continue;
            // A single sign must work for every interfering color coefficient.
            bool sign = x.minus != y.minus;
            if (x.body != y.body) {
                if (!budget) return false;
                const bool opposite = minus && *minus != sign;
                if (cancels(arena, x.body, y.body, opposite, budget)) sign ^= opposite;
                else if (!minus && cancels(arena, x.body, y.body, true, budget)) sign = !sign;
                else return false;
            }
            if (minus && *minus!=sign) return false;
            minus = sign;
        }
    } catch (const unsupported&) { return false; }
    return minus.has_value();
}
} // namespace helicity_proof

// The caller must retain both polarized branches. Use the paired sum only
// for real model inputs and derived parameters with real propagators.
inline std::vector<std::size_t> conjugate_partners(
    const Algebra& tree, const std::vector<std::vector<int>>& helicities,
    const std::vector<helicity_terms>& terms, const std::vector<int>& massive_ranks = {},
    const std::array<std::size_t,2>& incoming = {0,1}) {
    std::vector<std::size_t> result(helicities.size());
    std::iota(result.begin(),result.end(),0);
    if (helicities.size()<2 || terms.size()!=helicities.size()) return result;
    const auto n = helicities.front().size();
    if (!massive_ranks.empty() && massive_ranks.size()!=n) return result;
    std::map<std::vector<int>,std::size_t> rows;
    for (std::size_t i=0; i<terms.size(); ++i) {
        if (helicities[i].size()!=n || terms[i].permutation.size()!=n) continue;
        if (std::any_of(terms[i].permutation.begin(),terms[i].permutation.end(),
                        [n](int v){return v<0 || static_cast<std::size_t>(v)>=n;})) continue;
        rows.emplace(helicities[i],i);
    }
    // Share the work limit across the export, even for many helicities.
    // A failed or exhausted proof leaves both rows in the sum.
    std::size_t budget = 32768;
    for (const auto& [h,i] : rows) {
        auto flipped = h;
        for (auto& spin : flipped) spin = -spin;
        const auto it = rows.find(flipped);
        if (it==rows.end() || it->second<=i) continue;
        const auto j = it->second;
        if (helicity_proof::paired(tree,terms[i],terms[j],massive_ranks,incoming,budget)) {
            result[i]=j;
            result[j]=i;
        }
    }
    return result;
}

} // namespace hepcat::spinas_detail
