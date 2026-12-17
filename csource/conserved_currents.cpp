#include "conserved_currents.hpp"
#include "spinor_word.hpp"

#include <algorithm>
#include <optional>
#include <unordered_map>
#include <unordered_set>

namespace hepcat {
namespace {
using namespace spinor_detail;
using Mask = std::uint64_t;
// Bound the cost of visiting a large sewn expression. Expansion also
// enforces its own term and product limits, independent of this gate.
constexpr std::size_t max_input_leaves = 1u << 20;

unsigned width(Mask m) {
    unsigned n = 0;
    while (m) { ++n; m &= m-1; }
    return n;
}

struct currents {
    Algebra& a;
    const Id zero, minus;
    const Mask all;
    bool contracted = false;
    std::unordered_map<Id, Id> cleaned;
    explicit currents(Algebra& arena) : a(arena), zero(a.integer(0)), minus(a.integer(-1)),
        all((Mask(1) << a.masses().size())-1) {}

    Mask bit(int i) const { return external(a,i) ? Mask(1) << (i-1) : 0; }
    Mask massless(const End& e) const {
        return e.kind == Kind::Helicity && bit(e.leg) && a.masses()[e.leg-1] == zero ? bit(e.leg) : 0;
    }
    // Only unsigned sets of distinct external legs are momentum subsets.
    Mask subset(Id id) const {
        const auto& p = a.node(id);
        if (p.head != "Mom" || p.args.size() != 1) return 0;
        const auto& s = a.node(p.args[0]);
        if (s.head != "Multiparticle") return bit(a.leg(p.args[0]));
        Mask seen = 0;
        for (auto index : s.args) {
            const Mask leg = bit(a.leg(index));
            if (!leg || (seen & leg)) return 0;
            seen |= leg;
        }
        return seen;
    }
    // A proper pole partitions the external labels into two sets of at
    // least two. In particular, do not cancel a massless external p_i^2.
    Mask pole_momentum(Id id) const {
        const auto& power = a.node(id);
        if (power.head != "Power" || power.args.size() != 2 || power.args[1] != minus) return 0;
        const auto& den = a.node(power.args[0]);
        if (den.head != "PropDen" || den.args.size() != 2 || den.args[1] != zero) return 0;
        const auto q = subset(den.args.front());
        return width(q) >= 2 && width(all ^ q) >= 2 ? q : 0;
    }
    Id momentum(Mask m) {
        Word ids;
        for (int i=1; m; ++i) if (m & bit(i)) {
            ids.push_back(a.integer(i));
            m ^= bit(i);
        }
        return a.call("Mom",{ids.size()==1 ? ids.front() : a.call("Multiparticle",ids)});
    }
    // Q and its complement have opposite signs. On either side of a
    // massless external spinor, the adjacent p_i can first be omitted.
    Id canonical(Word v) {
        const auto left = endpoint(a,v.front()), right = endpoint(a,v.back());
        int sign = 1;
        for (std::size_t j=1;j+1<v.size();++j) {
            Mask p = subset(v[j]);
            Mask free = all;
            if (j==1) free &= ~massless(left);
            if (j+2==v.size()) free &= ~massless(right);
            const Mask direct = p & free, other = (~p) & free;
            if (!direct || !other) return zero;
            const bool reverse = width(other)<width(direct) ||
                (width(other)==width(direct) && other<direct);
            v[j] = momentum(reverse ? other : direct);
            if (reverse) sign = -sign;
        }
        return signedValue(a,sign,reduceSpinor(a,a.call("SpinorChain",std::move(v))));
    }

    // Word/propagator census before considering distribution. In particular,
    // do no scoring and no simplification on unrelated expressions.
    bool eligible(Id root) const {
        std::unordered_set<Id> seen;
        std::unordered_set<Mask> poles, slashes;
        Word todo{root};
        while (!todo.empty()) {
            Id id=todo.back();
            todo.pop_back();
            if (!seen.insert(id).second) continue;
            const auto& n=a.node(id);
            const auto& v=n.args;
            if (n.head=="Times" || n.head=="Plus") {
                todo.insert(todo.end(),v.begin(),v.end());
            } else if (n.head=="Power" && v.size()==2) {
                if (Mask q = pole_momentum(id)) {
                    if (slashes.count(q)) return true;
                    poles.insert(q);
                    poles.insert(all ^ q);
                } else if (a.leg(v[1])) todo.push_back(v[0]);
            } else if (n.head=="SpinorChain" && v.size()>=4) {
                for (bool right:{false,true}) {
                    const auto end=massless(endpoint(a,right?v.back():v.front()));
                    if (!end) continue;
                    Mask K=subset(v[right?v.size()-2:1]), Q=subset(v[right?v.size()-3:2]);
                    if (!K || !Q || !match(K,Q,end)) continue;
                    if (poles.count(Q)) return true;
                    slashes.insert(Q);
                    slashes.insert(all^Q);
                }
            }
        }
        return false;
    }

    // First remove null sandwiches without distributing products of sums.
    // Keep neighboring slashes intact until their common propagator is known.
    Id clean(Id id) {
        if (auto it=cleaned.find(id); it!=cleaned.end()) return it->second;
        const auto& n=a.node(id);
        Id out=id;
        if (n.head=="SpinorChain" && n.args.size()>=2) {
            const auto& v=n.args;
            const End l=endpoint(a,v.front()), r=endpoint(a,v.back());
            if (l.kind!=Kind::Unknown && r.kind!=Kind::Unknown &&
                (l.angle==r.angle)==(v.size()%2==0) &&
                std::all_of(v.begin()+1,v.end()-1,[&](Id x){return subset(x)!=0;})) {
                if (v.size()<=3) out=canonical(v);
                else {
                    if (!(subset(v[1])&~massless(l)) || !((all^subset(v[1]))&~massless(l)) ||
                        !(subset(v[v.size()-2])&~massless(r)) || !((all^subset(v[v.size()-2]))&~massless(r))) out=zero;
                }
            }
        } else if (n.head=="Plus" || n.head=="Times") {
            Word factors;
            for (auto x:n.args) {
                Id y=clean(x);
                if (y==zero && n.head=="Times") return cleaned[id]=zero;
                factors.push_back(y);
            }
            out=a.call(n.head,std::move(factors));
        } else if (n.head=="Power" && n.args.size()==2) {
            const int k=a.leg(n.args[1]);
            if (k && k<=8) out=a.pow(clean(n.args[0]),k);
            if (n.args[1]==minus && a.node(n.args[0]).head=="PropDen")
                out=a.pow(canonical_propagator(a,n.args[0]),-1);
        }
        cleaned.emplace(id,out);
        return out;
    }

    // At a massless endpoint i find K = sign*Q + c*p_i + residual*p_b.
    // The last term is optional. The offset is a multiple of sum_i p_i.
    struct difference {
        int sign, residual;
        Mask extra;
    };
    std::optional<difference> match(Mask K, Mask Q, Mask end) const {
        std::optional<difference> best;
        for (int sign:{1,-1}) {
            const Mask V = sign>0 ? Q : all^Q;
            const Mask plus = K & ~V & ~end, neg = V & ~K & ~end;
            if (!plus && !neg) return difference{sign,0,0};
            if (width(K & ~end)<=1 || width((all^K)&~end)<=1) continue;
            // After subtracting V the coefficients are -1,0,+1. A shift
            // by one is also possible if they all have the same sign.
            if (!neg || !plus) {
                const Mask delta=neg|plus;
                const Mask opposite=all & ~end & ~delta;
                if (width(delta)==1) best=difference{sign,neg?-1:1,delta};
                if (width(opposite)==1) best=difference{sign,neg?1:-1,opposite};
            }
        }
        return best;
    }

    // Apply K Q = sign*Q^2 + residual*p_b Q inside the actual monomial
    // containing 1/Q^2. One piece loses a pole. The other stays on it.
    // The two orders can now cancel by ordinary exact collection.
    Id contract(const Word& terms, std::size_t chain, std::size_t pole, bool right,
                difference d) {
        contracted=true;
        Word v=a.node(terms[chain]).args;
        const std::size_t pos=right ? v.size()-3 : 1;
        Word shorter=v;
        shorter.erase(shorter.begin()+pos,shorter.begin()+pos+2);
        Word result=terms;
        result[chain]=canonical(std::move(shorter));
        result[pole]=a.integer(d.sign);
        Id contact=a.mul(result);
        if (!d.extra) return contact;
        v[right ? pos+1 : pos] = momentum(d.extra);
        result[pole]=terms[pole];
        result[chain]=signedValue(a,d.residual,canonical(std::move(v)));
        return a.add({contact,a.mul(std::move(result))});
    }
    Id term(Id id) {
        const auto& n=a.node(id);
        if (n.head!="Times") return id;
        const auto& factors=n.args;
        for (std::size_t j=0;j<factors.size();++j) {
            const auto& node=a.node(factors[j]);
            const auto& v=node.args;
            if (node.head!="SpinorChain" || v.size()<4) continue;
            const End l=endpoint(a,v.front()), r=endpoint(a,v.back());
            if ((l.angle==r.angle)!=(v.size()%2==0) || l.kind==Kind::Unknown || r.kind==Kind::Unknown ||
                !std::all_of(v.begin()+1,v.end()-1,[&](Id x){return subset(x)!=0;})) continue;
            for (bool right:{false,true}) {
                const Mask end=massless(right ? r : l);
                if (!end) continue;
                const Mask K=subset(v[right?v.size()-2:1]), Q=subset(v[right?v.size()-3:2]);
                const auto d=match(K,Q,end);
                if (!d) continue;
                for (std::size_t i=0;i<factors.size();++i) {
                    const Mask pole = pole_momentum(factors[i]);
                    if (pole && (pole==Q || pole==(all^Q))) return contract(factors,j,i,right,*d);
                }
            }
        }
        return id;
    }
};
} // namespace

Id contract_conserved_currents(Algebra& a,Id input) {
    if (!a.shells().empty() || a.masses().size()<3 || a.masses().size()>=64 ||
        a.cost(input)>max_input_leaves || std::find(a.masses().begin(),a.masses().end(),a.integer(0))==a.masses().end())
        return input;
    currents reduce(a);
    if (!reduce.eligible(input)) return input;
    const Id local=reduce.clean(input);
    Id best=input;
    if (const auto sum = expand_current_products(a, local)) {
        const auto& n=a.node(*sum);
        Word out;
        if (n.head=="Plus") {
            for (Id t:n.args) out.push_back(reduce.term(t));
        } else out.push_back(reduce.term(*sum));
        Id joined=a.add(std::move(out));
        if (reduce.contracted && a.cost(joined)<a.cost(local)) best=joined;
    }
    if (best==input || a.cost(best)>=a.cost(input)) return input;
    try {
        if (reported_expression_complexity(a,best)<reported_expression_complexity(a,input)) return best;
    } catch (const std::length_error&) {
        // An optional rewrite must never make an unscorable input fail.
    } catch (const std::overflow_error&) {
    }
    return input;
}
} // namespace hepcat
