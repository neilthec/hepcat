// Constructive images of previously calculated processes. No reference amplitude
// enters the transformation. The constructor decides acceptance on the target cuts.
#pragma once
#include "amplitude.hpp"
#include "spinor_word.hpp"

#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <sstream>
#include <unordered_map>

namespace native_partners {
using namespace hepcat;
using names = std::vector<std::string>;
namespace fs = std::filesystem;

// Choose an independent numerical representation when the native reduction
// itself exhibits cancellation. The independent reference is never consulted.
inline bool needs_independent_order(const validation_report& report) {
    const bool has_spurious = std::any_of(report.checks.begin(),report.checks.end(),
        [](const auto& row) {
            return row.kind=="Spurious" && row.status==check_outcome::pass && row.samples>0;
        });
    return has_spurious && std::any_of(report.numerical.begin(),report.numerical.end(),
        [](const auto& row) {
            return row.kind=="FinalReduction" && row.status==check_outcome::pass && row.replays>0;
        });
}

struct source {
    names particles;
    fs::path expression;
    std::pair<std::size_t,std::size_t> size;
};
struct image {
    std::vector<int> legs; // Source label i+1 becomes legs[i]+1.
    std::map<std::string,std::string> parameters;
    bool parity = false;
    bool conjugate = false;
    int changes = 0;
};

class catalog {
    const model& sm;
    // Neutral-vector vertices distinguish electric and weak charges, including
    // chiral charges. Charged vertices identify the partner in a weak doublet.
    std::map<std::string,std::multiset<std::string>> neutral;
    // Match a coupling by the exact spinor tensor it multiplies in the
    // same neutral cubic vertex. Several coefficients on one tensor are ambiguous.
    using charge_terms = std::map<std::string,std::set<std::string>>;
    std::map<std::string,charge_terms> charges;
    std::map<std::string,std::set<std::string>> partners;
    std::map<std::string,source> entries;

    void record_charges(const std::string& flavor,const std::string& boson,Id root) {
        const auto& tree=sm.algebra();
        const auto& sum=tree.node(root);
        auto& definitions=charges[flavor];
        for (Id term:sum.head=="Plus" ? sum.args : std::vector<Id>{root}) {
            const auto& product=tree.node(term);
            if (product.head!="Times") continue;
            std::optional<Id> parameter;
            std::vector<std::string> tensors;
            for (Id x:product.args) {
                if (tree.node(x).head=="ModelParameter" && !parameter) parameter=x;
                else if (tree.node(x).head=="SpinorChain") tensors.push_back(tree.format(x));
                else { tensors.clear(); break; }
            }
            if (!parameter || tensors.empty()) continue;
            std::sort(tensors.begin(),tensors.end());
            std::string signature=boson;
            for (const auto& tensor:tensors) signature+=" "+tensor;
            definitions[signature].insert(tree.format(*parameter));
        }
    }

    std::optional<image> match(const names& from,const names& to,
                               std::vector<int> order,int mode) const {
        image out{std::move(order),{},mode != 0,mode == 2,0};
        std::map<std::string,std::string> flavors, inverse;
        auto bind=[&](const std::string& x,const std::string& y) {
            auto [a,added]=flavors.emplace(x,y);
            auto [b,unused]=inverse.emplace(y,x);
            return a->second==y && b->second==x;
        };
        for (size_t i=0;i<from.size();++i) {
            const auto& x=from[i];
            const auto& y=to[out.legs[i]];
            const auto& a=sm.particle(x);
            if (a.spin2!=1) {
                const bool flip=out.conjugate || (out.parity && a.spin2==2 && a.mass=="0");
                if ((flip?sm.antiparticle(x):x)!=y) return {};
                continue;
            }
            const auto& b=sm.particle(y);
            if (b.spin2!=1 || a.color!=b.color || a.auxiliary!=b.auxiliary ||
                (a.mass=="0")!=(b.mass=="0") || (x==a.name) != ((y==b.name) != out.conjugate) ||
                !bind(a.name,b.name)) return {};
            out.changes+=a.name!=b.name;
        }
        // With one fermion pair a different charge can multiply the same
        // kinematic expression. Rank these below identical vertex signatures.
        // The target model fixes the normalization and checks every channel.
        for (const auto& [a,b]:flavors) {
            if (neutral.at(a)==neutral.at(b)) continue;
            if (std::count_if(from.begin(),from.end(),[&](const auto& x){
                    return sm.particle(x).spin2==1;
                })!=2) return {};
            out.changes+=10;
        }
        // A virtual fermion may be absent from the external mass list. Extend
        // an external flavor substitution across each unique charged partner.
        const auto external=flavors;
        for (const auto& [a,b]:external) {
            const auto x=partners.find(a), y=partners.find(b);
            if (x!=partners.end() && y!=partners.end() && x->second.size()==1 && y->second.size()==1 &&
                !bind(*x->second.begin(),*y->second.begin())) return {};
        }
        for (const auto& [a,b]:flavors) {
            const auto& m=sm.particle(a).mass;
            const auto& n=sm.particle(b).mass;
            if (m!=n) {
                if (m=="0" || n=="0") return {};
                if (out.parameters.emplace(m,n).first->second!=n) return {};
            }
            auto from_charges=charges.find(a), to_charges=charges.find(b);
            if (from_charges==charges.end() || to_charges==charges.end()) continue;
            for (const auto& [tensor,source]:from_charges->second) {
                const auto dest=to_charges->second.find(tensor);
                if (source.size()!=1 || dest==to_charges->second.end() || dest->second.size()!=1) continue;
                const auto& target=*dest->second.begin();
                if (out.parameters.emplace(*source.begin(),target).first->second!=target) return {};
            }
        }
        return out;
    }
    static std::optional<Id> transform(Algebra& a,Id root,const image& move) {
        std::map<Id,Id> parameters;
        for (const auto& [from,to]:move.parameters)
            if (from!=to) parameters.emplace(a.parse(from),a.parse(to));
        struct unsupported {};
        std::unordered_map<Id,Id> cache;
        auto visit=[&](auto self,Id id)->Id {
            if (auto m=parameters.find(id);m!=parameters.end()) return m->second;
            if (auto saved=cache.find(id);saved!=cache.end()) return saved->second;
            const auto n=a.node(id);
            if (!n.compound || n.head=="ModelParameter" || n.head=="Rational") return id;
            auto args=n.args;
            auto head=n.head.substr(n.head.find_last_of('`')+1);
            auto label=[&](Id old) {
                if (a.node(old).head=="Multiparticle") return self(self,old);
                const int index=a.leg(old);
                if (index<=0 || size_t(index)>move.legs.size()) throw unsupported{};
                return a.integer(move.legs[index-1]+1);
            };
            if (head=="Spinor") {
                auto end=spinor_detail::endpoint(a,id);
                if (end.kind!=spinor_detail::Kind::Spin && end.kind!=spinor_detail::Kind::Helicity)
                    throw unsupported{};
                args[end.typeSlot+1]=label(end.label);
                if (move.parity) args[end.typeSlot]=a.atom(end.angle?"\"Square\"":"\"Angle\"");
                if (end.indexed) args.back()=self(self,args.back());
            } else if (head=="Multiparticle" || head=="MomProd" || head=="Mandelstahm") {
                for (auto& slot:args) slot=label(slot);
                if (head=="Multiparticle")
                    std::sort(args.begin(),args.end(),[&](Id x,Id y){return a.leg(x)<a.leg(y);});
            } else if (head=="Mom" || head=="Mass" || head=="ColorIndex" || head=="VectorSpinIndex") {
                args.at(0)=label(args.at(0));
            } else if (head=="colorInternalIndex" || head=="ColorInternalIndex") {
                return id;
            } else {
                for (auto& slot:args) slot=self(self,slot);
            }
            return cache[id]=a.call(n.head,std::move(args));
        };
        try { return visit(visit,root); } catch (const unsupported&) { return {}; }
    }
public:
    explicit catalog(const model& vertices):sm(vertices) {
        for (const auto& p:sm.particles()) if (p.spin2==1) neutral[p.name];
        for (const auto& vertex:sm.vertices()) {
            if (vertex.legs.size()!=3) continue;
            names fermions;
            std::string boson;
            for (const auto& x:vertex.legs) {
                if (sm.particle(x).spin2==1) fermions.push_back(sm.particle(x).name);
                else boson=x;
            }
            if (fermions.size()!=2 || sm.particle(boson).spin2!=2) continue;
            if (fermions[0]==fermions[1]) {
                record_charges(fermions[0],boson,vertex.expression);
                auto factor=sm.algebra().format(vertex.factor);
                auto m=sm.particle(fermions[0]).mass;
                if (m!="0")
                    for (size_t i=0;(i=factor.find(m,i))!=std::string::npos;i+=5)
                        factor.replace(i,m.size(),"@mass");
                neutral[fermions[0]].insert(boson+" "+factor);
            } else {
                partners[fermions[0]].insert(fermions[1]);
                partners[fermions[1]].insert(fermions[0]);
            }
        }
    }
    void remember(const std::string& id,const names& legs,const fs::path& path,
                  std::size_t complexity,std::size_t leaves) {
        const auto size=std::make_pair(complexity,leaves);
        auto it=entries.find(id);
        if (it==entries.end() || size<=it->second.size)
            entries.insert_or_assign(id,source{legs,path,size});
    }
    std::vector<amp_expression> candidates(const std::string& id,const names& target,const names& masses,
                                           bool preserve_leg_order = false) const {
        struct proposal { int score; const source* original; image map; };
        std::vector<proposal> plans;
        for (const auto& [key,src]:entries) {
            if (key==id) {
                std::vector<int> order(target.size());
                std::iota(order.begin(),order.end(),0);
                plans.push_back({-1,&src,{order,{}}});
                continue;
            }
            for (int mode=0;mode<3;++mode) {
                // In a chiral model parity and charge conjugation followed by
                // parity can match the same labels but give different residues.
                std::optional<proposal> best;
                // A multiset of bosons prunes charge, helicity and species
                // mismatches before enumerating identical-fermion permutations.
                names expected,actual;
                for (const auto& x:src.particles) {
                    const auto& p=sm.particle(x);
                    if (p.spin2!=1) expected.push_back(mode==2 || (mode==1 && p.spin2==2 && p.mass=="0")?sm.antiparticle(x):x);
                }
                for (const auto& x:target) if (sm.particle(x).spin2!=1) actual.push_back(x);
                std::sort(expected.begin(),expected.end());
                std::sort(actual.begin(),actual.end());
                if (actual!=expected) continue;
                std::vector<int> order(target.size());
                std::iota(order.begin(),order.end(),0);
                do {
                    auto m=match(src.particles,target,order,mode);
                    if (!m) continue;
                    const int symmetry_cost=mode==0?0:(mode==2?5:10);
                    int score=20*m->changes+symmetry_cost;
                    for (size_t j=0;j<order.size();++j) score+=int(j)!=order[j];
                    if (!best || score<best->score) best=proposal{score,&src,std::move(*m)};
                } while (!preserve_leg_order && std::next_permutation(order.begin(),order.end()));
                if (best) plans.push_back(std::move(*best));
            }
        }
        std::stable_sort(plans.begin(),plans.end(),[](const auto& x,const auto& y){
            if (x.score!=y.score) return x.score<y.score;
            return x.original->size<y.original->size;
        });
        constexpr std::size_t candidate_limit = 4;
        if (!plans.empty()) {
            // A flavor or helicity image can be far cheaper to check than
            // replaying the target's own older expression. Give one such
            // image the first trial and keep the closest match as fallback.
            auto cheapest = std::min_element(plans.begin(), plans.end(), [](const auto& x, const auto& y) {
                return x.original->size < y.original->size;
            });
            if (cheapest->original->size.first < plans.front().original->size.first / candidate_limit)
                std::rotate(plans.begin(), cheapest, std::next(cheapest));
        }
        Algebra a;
        std::vector<Id> external;
        for (const auto& mass:masses) external.push_back(a.parse(mass));
        a.setKinematics(external,{});
        std::set<Id> seen;
        std::vector<amp_expression> result;
        for (const auto& plan:plans) {
            std::ifstream in(plan.original->expression);
            if (!in) continue;
            std::string text((std::istreambuf_iterator<char>(in)),{});
            const auto expression=transform(a,a.parse(text),plan.map);
            if (expression && seen.insert(*expression).second) result.emplace_back(a,*expression,masses);
            // Four distinct starting forms keep unsuccessful symmetry searches bounded.
            if (result.size()==candidate_limit) break;
        }
        return result;
    }
};
} // namespace native_partners
