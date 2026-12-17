// Compare exact sparse normal forms in a small number of external-momentum
// bases. A basis choice is shared by every occurrence of an oriented chain.
#include "reduce.hpp"
#include "conserved_currents.hpp"
#include "vector_basis.hpp"

#include <algorithm>
#include <array>
#include <iterator>
#include <set>
#include <limits>
#include <optional>
#include <unordered_map>
#include <unordered_set>

namespace hepcat {
namespace {
using Terms = std::vector<Id>;
using Rank = std::pair<std::size_t, std::size_t>;
constexpr std::size_t maxTerms = 4096;
constexpr std::size_t maxProducts = 60000;
constexpr std::size_t scoreTerms = 131072;
constexpr std::size_t scoreProducts = 4000000;
constexpr int scorePower = 4096;
constexpr std::size_t maxScore = std::numeric_limits<std::size_t>::max()/2;
std::size_t cappedMul(std::size_t a, std::size_t b) {
    return a && b > maxScore/a ? maxScore : a*b;
}
struct TooLarge {};

int spinLeg(const Algebra& a, Id spin) {
    const auto& n = a.node(spin);
    if (n.head != "Spinor" || (n.args.size()!=3 && n.args.size()!=5)) return 0;
    const auto& kind=a.node(n.args[0]).head;
    if (kind!="\"Spin\"" && kind!="\"Helicity\"") return 0;
    auto position=n.args.size()==5 ? 2 : 1;
    const auto& chirality=a.node(n.args[position]).head;
    if (chirality!="\"Square\"" && chirality!="\"Angle\"") return 0;
    if (position==2) {
        const auto& variance=a.node(n.args[1]).head;
        if (kind!="\"Spin\"" || (variance!="\"Upper\"" && variance!="\"Lower\"")) return 0;
    }
    int leg=a.leg(n.args[position+1]);
    return static_cast<std::size_t>(leg)<=a.masses().size() ? leg : 0;
}

bool ordinaryMomentum(const Algebra& a, Id value) {
    const auto& mom=a.node(value);
    if (mom.head!="Mom" || mom.args.size()!=1) return false;
    const auto& data=a.node(mom.args[0]);
    auto external=[&](Id index) {
        int leg=a.leg(index);
        return leg>0 && static_cast<std::size_t>(leg)<=a.masses().size();
    };
    if (data.head=="Multiparticle")
        return !data.args.empty() && std::all_of(data.args.begin(),data.args.end(),external);
    return external(mom.args[0]);
}

int chirality(const Algebra& a, Id endpoint) {
    if (!spinLeg(a,endpoint)) return 0;
    const auto& s=a.node(endpoint);
    const auto& ch=a.node(s.args[s.args.size()==5 ? 2 : 1]);
    return ch.head=="\"Square\"" ? -1 : 1;
}

// Subtracting the coefficient of the pivot from every momentum coefficient
// uses sum_i p_i = 0. Prefer a nonendpoint pivot so that a momentum on either
// endpoint can subsequently disappear by its own external Dirac equation.
Id projectChain(Algebra& a, Id value, unsigned order) {
    const auto& n = a.node(value);
    if (n.head != "SpinorChain" || n.args.size()!=3) return value;
    int left = spinLeg(a,n.args.front()), right = spinLeg(a,n.args.back());
    if (!left || !right || left==right ||
        chirality(a,n.args.front())!=-chirality(a,n.args.back()) ||
        !ordinaryMomentum(a,n.args[1])) return value;
    int count = static_cast<int>(a.masses().size());
    const auto& slot = a.node(n.args[1]);
    if (slot.head != "Mom" || slot.args.size()!=1) return value;
    const auto& label = a.node(slot.args[0]);
    Terms members = label.head=="Multiparticle" ? label.args : Terms{slot.args[0]};
    std::vector<int> weight(count+1);
    for (Id member : members) {
        int i = a.leg(member);
        if (i<1 || i>count) return value;
        ++weight[i];
    }
    int pivot = 0;
    // The extra trial keeps the original momentum basis and only expands sums.
    if (order<static_cast<unsigned>(count)) {
        for (int j=0; j<count && !pivot; ++j) {
            int leg = 1+(order+j)%count;
            if (leg!=left && leg!=right) pivot=leg;
        }
        if (!pivot) return value;
    }
    Terms output;
    for (int i=1; i<=count; ++i) {
        int coefficient=weight[i]-weight[pivot];
        if (!coefficient) continue;
        Id changed=a.call("SpinorChain",{n.args.front(),a.call("Mom",{a.integer(i)}),n.args.back()});
        output.push_back(a.mul({a.integer(coefficient), reduceSpinor(a,changed)}));
    }
    return a.add(std::move(output));
}

// Numeric coefficients and repeated factors are combined by Algebra at each
// multiplication boundary. Inverse powers are indivisible coefficients here.
class Expansion {
public:
    Expansion(Algebra& a, int pivot, std::size_t terms = maxTerms, std::size_t products = maxProducts, int power_limit = 8)
        : algebra(a), order(pivot), term_limit(terms), product_limit(products), exponent_limit(power_limit) {}
    Id run(Id id) {
        auto cached=memo.find(id);
        if (cached!=memo.end()) return cached->second;
        const auto& n=algebra.node(id);
        Id result=id;
        if (n.head=="Plus") {
            Terms terms;
            for (Id term : n.args) terms.push_back(run(term));
            result=algebra.add(std::move(terms));
        } else if (n.head=="Times") {
            result=algebra.integer(1);
            for (Id factor : n.args) result=product(result,run(factor));
        } else if (n.head=="Power" && n.args.size()==2) {
            int exponent=algebra.leg(n.args[1]);
            if (exponent>exponent_limit && (algebra.node(n.args[0]).head=="Plus" || algebra.node(n.args[0]).head=="Times"))
                throw TooLarge{};
            if (exponent && exponent<=exponent_limit) {
                Id base=run(n.args[0]);
                if (algebra.node(base).head=="Plus") {
                    result=base;
                    for (int j=1; j<exponent; ++j) result=product(result,base);
                } else result=algebra.pow(base,exponent);
            }
        } else if (order>=0 && n.head=="SpinorChain") {
            result=projectChain(algebra,id,order);
        }
        if (algebra.node(result).head=="Plus" && algebra.node(result).args.size()>term_limit) throw TooLarge{};
        memo.emplace(id,result);
        return result;
    }
private:
    Algebra& algebra;
    int order;
    std::size_t term_limit, product_limit;
    int exponent_limit;
    std::size_t work=0;
    std::unordered_map<Id,Id> memo;
public:
    void charge(std::size_t left, std::size_t right) {
        if (right && left > (product_limit - work) / right) throw TooLarge{};
        work += left * right;
    }
    Id product(Id x, Id y) {
        const auto& nx=algebra.node(x); const auto& ny=algebra.node(y);
        const bool xsum=nx.head=="Plus", ysum=ny.head=="Plus";
        if (!xsum && !ysum) return algebra.mul({x,y});
        const Terms xs=xsum ? nx.args : Terms{x}, ys=ysum ? ny.args : Terms{y};
        if (ys.size() && xs.size() > term_limit/ys.size()) throw TooLarge{};
        charge(xs.size(), ys.size());
        Terms terms;
        terms.reserve(xs.size()*ys.size());
        for (Id u : xs) for (Id v : ys) terms.push_back(algebra.mul({u,v}));
        return algebra.add(std::move(terms));
    }
};

struct Measure { std::size_t branches=1, degree=0; };
Measure measure(const Algebra& a, Id id) {
    const auto& n=a.node(id);
    if (n.head=="Times") {
        Measure result;
        for (Id factor : n.args) {
            auto m=measure(a,factor);
            result.branches=cappedMul(result.branches,m.branches);
            result.degree=std::min(maxScore,result.degree+m.degree);
        }
        return result;
    }
    if (n.head=="Power" && n.args.size()==2) {
        const int power=a.leg(n.args[1]);
        if (!power) return {};
        auto m=measure(a,n.args[0]);
        m.degree=cappedMul(m.degree,power);
        if (m.branches>1) {
            auto branches=m.branches;
            for (int j=1; j<power && m.branches<maxScore; ++j) m.branches=cappedMul(m.branches,branches);
        }
        return m;
    }
    if (n.head=="MomProd" || n.head=="Mandelstahm") return {1,2};
    if (n.head=="Mom") return {1,1};
    if (n.head!="SpinorChain" && n.head!="SpinorTrace") return {};
    std::size_t start=n.head=="SpinorChain" ? 1 : 0;
    if (n.args.size()<2*start) return {};
    Measure result{1,n.args.size()-2*start};
    for (std::size_t i=start; i<n.args.size()-start; ++i) {
        const auto& slot=a.node(n.args[i]);
        if (slot.head=="Mom" && slot.args.size()==1) {
            const auto& label=a.node(slot.args[0]);
            if (label.head=="Multiparticle" && label.args.size()>=2) {
                std::set<Id> members;
                for (Id value : label.args) {
                    mpq_class literal;
                    if (!a.number(value,literal) || literal.get_den()!=1 || !members.insert(value).second) break;
                }
                if (members.size()==label.args.size()) result.branches=cappedMul(result.branches,members.size());
            }
        }
    }
    return result;
}

std::size_t score(const Algebra& a, Id expanded) {
    const auto& n=a.node(expanded);
    if (n.head!="Plus") {
        Measure m=measure(a,expanded);
        return cappedMul(m.branches,1+cappedMul(4,m.degree));
    }
    std::size_t total=0;
    for (Id term : n.args) total=std::min(maxScore,total+score(a,term));
    return total;
}

// Collect common literal factors from subsets of the terms as well as across
// the whole sum. A product remains factored at its original pole.
Id factor(Algebra& a, Id expanded, unsigned depth=0, std::size_t* budget=nullptr) {
    const auto& n=a.node(expanded);
    if (n.head!="Plus" || n.args.size()<2 || depth>60) return expanded;
    if (budget) {
        for (Id term : n.args) {
            const auto& t = a.node(term);
            const auto work = t.head == "Times" ? t.args.size() : std::size_t{1};
            if (work > *budget) { *budget = 0; return expanded; }
            *budget -= work;
        }
    }
    std::map<Id,std::size_t> freq;
    for (Id term : n.args) {
        const auto& t=a.node(term);
        if (t.head=="Times") for (Id f : t.args) ++freq[f];
        else ++freq[term];
    }
    std::size_t best=0;
    Id atom=0;
    for (const auto& entry : freq) {
        if (entry.second < 2) continue;
        std::size_t gain=(entry.second-1)*a.cost(entry.first);
        if (gain>best) {atom=entry.first; best=gain;}
    }
    if (!best) return expanded;
    Terms included,others;
    for (Id term : n.args) {
        const auto& t=a.node(term);
        Terms factors=t.head=="Times" ? t.args : Terms{term};
        auto pos=std::find(factors.begin(),factors.end(),atom);
        if (pos==factors.end()) others.push_back(term);
        else {
            factors.erase(pos);
            included.push_back(a.mul(std::move(factors)));
        }
    }
    Id grouped=factor(a,a.add(std::move(included)),depth+1,budget);
    Id outside=factor(a,a.add(std::move(others)),depth+1,budget);
    Id result=a.add({a.mul({atom,grouped}),outside});
    return a.cost(result)<a.cost(expanded) ? result : expanded;
}

// Expose a Dirac endpoint with the two-component determinant identity.
// Try a bare bracket times a one-momentum sandwich. This is a two-output
// identity. Keeping both outputs includes every off-shell remainder.
Id schoutenPair(Algebra& a, Id bracket, Id sandwich, bool cutAtRight) {
    const auto& u=a.node(bracket).args;
    const auto& v=a.node(sandwich).args;
    if (!ordinaryMomentum(a,v[1])) return bracket;
    int type=chirality(a,u.front());
    int v1=chirality(a,v.front()), v2=chirality(a,v.back());
    if (!type || chirality(a,u.back())!=type || !v1 || v1!=-v2 ||
        (cutAtRight ? v2 : v1)!=type) return bracket;
    auto sew=[&](Id left, bool inserted, Id right) {
        Terms w{left};
        if (inserted) w.push_back(v[1]);
        w.push_back(right);
        return reduceSpinor(a,a.call("SpinorChain",std::move(w)));
    };
    Id t1=a.mul({sew(v.back(),!cutAtRight,u.back()),sew(v.front(),cutAtRight,u.front())});
    Id t2=a.mul({sew(v.back(),!cutAtRight,u.front()),sew(v.front(),cutAtRight,u.back())});
    int sign=cutAtRight ? 1 : -1;
    return a.add({a.mul({a.integer(sign),t1}),a.mul({a.integer(-sign),t2})});
}

// An exact sparse polynomial in spinor monomials. Isolating the rational
// coefficient lets an identity cancel a fraction of a term or several terms
// with different overall coefficients, as often occurs after sewing.
using Polynomial = TensorCoordinates;

void accumulate(Algebra& a, Polynomial& poly, Id expression, long sign=1) {
    const auto& n=a.node(expression);
    if (n.head=="Plus") {
        for (auto term : n.args) accumulate(a,poly,term,sign);
        return;
    }
    mpq_class coeff(1);
    Id mono=expression;
    if (a.number(expression,coeff)) mono=a.integer(1);
    else if (n.head=="Times" && !n.args.empty() && a.number(n.args.front(),coeff))
        mono=a.mul(Terms(n.args.begin()+1,n.args.end()));
    auto& c=poly[mono];
    c+=sign*coeff;
    if (c==0) poly.erase(mono);
}

Id polynomialExpr(Algebra& a,const Polynomial& poly) {
    Terms terms;
    for (const auto& [monomial,coefficient] : poly)
        terms.push_back(a.mul({a.exact(coefficient),monomial}));
    return a.add(std::move(terms));
}

// Ordinary Schouten on two bare brackets, oriented to match their supplied
// endpoints: (ab)(cd) = (ac)(bd) - (ad)(bc).
std::optional<Id> bareExchange(Algebra& a, const Terms& u, const Terms& v) {
    auto type=chirality(a,u.front());
    if (!type || chirality(a,u.back())!=type || chirality(a,v.front())!=type ||
        chirality(a,v.back())!=type) return std::nullopt;
    auto bracket=[&](Id l,Id r) { return reduceSpinor(a,a.call("SpinorChain",{l,r})); };
    return a.add({a.mul({bracket(u[0],v[0]),bracket(u[1],v[1])}),
        a.mul({a.integer(-1),bracket(u[0],v[1]),bracket(u[1],v[0])})});
}

Terms rewrites(Algebra& a,Id unit) {
    const auto& n=a.node(unit);
    Terms factors=n.head=="Times" ? n.args : Terms{unit};
    struct Factor { Id base; int power; std::size_t slot; };
    std::vector<Factor> chains;
    for (size_t i=0;i<factors.size();++i) {
        Id base=factors[i];
        int power=1;
        const auto& f=a.node(base);
        if (f.head=="Power" && f.args.size()==2) {
            base=f.args[0];
            power=a.leg(f.args[1]);
        }
        const auto& chain=a.node(base);
        if (power>0 && chain.head=="SpinorChain" && (chain.args.size()==2 || chain.args.size()==3))
            chains.push_back({base,power,i});
    }
    // Cap the quadratic pair enumeration independently of powers.
    if (chains.size()>12) return {};
    Terms alternatives;
    auto withSwap=[&](const Factor& f,const Factor* g,Id replacement) {
        auto rest=factors;
        rest[f.slot]=a.pow(f.base,f.power-1);
        if (g) rest[g->slot]=a.pow(g->base,g->power-1);
        rest.push_back(replacement);
        const auto alt=Expansion(a,-1).run(a.mul(std::move(rest)));
        if (alt!=unit && std::find(alternatives.begin(),alternatives.end(),alt)==alternatives.end())
            alternatives.push_back(alt);
    };
    for (size_t i=0;i<chains.size();++i) {
        const auto& f=chains[i];
        const auto& u=a.node(f.base).args;
        if (u.size()==3 && ordinaryMomentum(a,u[1]) && a.node(a.node(u[1]).args[0]).args.empty() &&
            chirality(a,u[0]) && chirality(a,u[0])==-chirality(a,u[2])) {
            int leg=a.leg(a.node(u[1]).args[0]);
            Terms sum;
            for (size_t j=1;j<=a.masses().size();++j) {
                if (int(j)==leg) continue;
                sum.push_back(reduceSpinor(a,a.call("SpinorChain",{u[0],a.call("Mom",{a.integer(j)}),u[2]})));
            }
            withSwap(f,nullptr,a.mul({a.integer(-1),a.add(std::move(sum))}));
        }
        for (size_t j=i+1;j<chains.size();++j) {
            const auto& g=chains[j];
            const auto& v=a.node(g.base).args;
            if (u.size()==3 && v.size()==3) {
                if (auto exchange=commonMomentumSwap(a,f.base,g.base)) withSwap(f,&g,*exchange);
            } else if (u.size()==2 && v.size()==2) {
                auto exchange=bareExchange(a,u,v);
                if (exchange) withSwap(f,&g,*exchange);
            } else {
                Id bare=u.size()==2 ? f.base : g.base;
                Id slash=u.size()==3 ? f.base : g.base;
                for (bool right : {false,true}) {
                    Id next=schoutenPair(a,bare,slash,right);
                    if (next!=bare) withSwap(f,&g,next);
                }
            }
        }
    }
    return alternatives;
}

using Relations = std::map<Id,std::vector<Polynomial>>;
Id sparseDescent(Algebra& a,Id source,Relations& relations) {
    const auto& n=a.node(source);
    if (n.head!="Plus" || n.args.size()>220) return source;
    Polynomial value;
    accumulate(a,value,source);
    std::map<Id,long> weights;
    auto weight=[&](Id mono) {
        auto [it,added]=weights.emplace(mono,0L);
        if (added) it->second=static_cast<long>(std::min<std::size_t>(1000000,score(a,mono)));
        return it->second;
    };
    // Only a scale that zeros an existing coordinate can improve support.
    // Compare the weight removed at each exact scale with the weight introduced.
    for (int iteration=0;iteration<256;++iteration) {
        long bestGain=0;
        const Polynomial* best=nullptr;
        mpq_class scale;
        for (const auto& [sourceID,sourceCoeff] : value) {
            auto [cache,fresh]=relations.try_emplace(sourceID);
            if (fresh) {
                for (Id alt : rewrites(a,sourceID)) {
                    Polynomial direction;
                    accumulate(a,direction,alt);
                    accumulate(a,direction,sourceID,-1);
                    if (!direction.empty() && direction.size()<=10) cache->second.push_back(std::move(direction));
                }
            }
            for (const auto& direction : cache->second) {
                long penalty=0;
                std::map<mpq_class,long> hits;
                for (const auto& [id,coef] : direction) {
                    auto existing=value.find(id);
                    if (existing==value.end()) penalty+=weight(id);
                    else hits[-existing->second/coef]+=weight(id);
                }
                for (const auto& [candidate,saved] : hits) {
                    if (saved-penalty>bestGain) {
                        bestGain=saved-penalty;
                        best=&direction;
                        scale=candidate;
                    }
                }
            }
        }
        if (!best) break;
        for (const auto& [id,coef] : *best) {
            auto& entry=value[id];
            entry+=scale*coef;
            if (entry==0) value.erase(id);
        }
    }
    return polynomialExpr(a,value);
}

// Build an identity neighborhood only for ordinary coherent four-leg tensors.
// Each massive spin state occurs exactly twice in every eligible monomial.
bool coherentTensor(const Algebra& a,Id source) {
    if (a.masses().size()!=4) return false;
    for (Id mass : a.masses()) if (a.node(mass).head=="0") return false;
    const auto& n=a.node(source);
    auto check=[&](Id term) {
        const auto& t=a.node(term);
        std::array<unsigned,4> occurrences{};
        for (Id f : (t.head=="Times" ? t.args : Terms{term})) {
            Id base=f;
            int power=1;
            if (a.node(f).head=="Power" && a.node(f).args.size()==2) {
                base=a.node(f).args[0];
                power=a.leg(a.node(f).args[1]);
            }
            const auto& s=a.node(base);
            if (s.head!="SpinorChain") continue;
            if (power<1 || power>2 || s.args.size()<2 || s.args.size()>3) return false;
            if (s.args.size()==3 && !ordinaryMomentum(a,s.args[1])) return false;
            for (Id end : {s.args.front(),s.args.back()}) {
                const auto& k=a.node(end);
                if (k.head!="Spinor" || k.args.size()!=3 || a.node(k.args[0]).head!="\"Spin\"") return false;
                int label=spinLeg(a,end);
                if (!label) return false;
                occurrences[label-1]+=power;
            }
        }
        return std::all_of(occurrences.begin(),occurrences.end(),[](auto i){return i==2;});
    };
    return n.head=="Plus" && !n.args.empty() && n.args.size()<=256 &&
           std::all_of(n.args.begin(),n.args.end(),check);
}

// Use a common momentum basis for the source and both sides of every identity.
// Contracting the resulting Dirac endpoints merges different witnesses onto
// the same sparse coordinates. Terms can then cancel across several identities.
Id tensorSupport(Algebra& a,Id source,unsigned order) {
    Id normalized=Expansion(a,order).run(source);
    Polynomial coordinates;
    accumulate(a,coordinates,normalized);
    if (coordinates.empty() || coordinates.size()>150) return source;
    std::vector<Polynomial> rows;
    std::set<Polynomial> seenRows;
    std::set<Id> visited, front;
    std::map<Id,std::size_t> weights;
    for (const auto& [id,c] : coordinates) {
        front.insert(id);
        weights[id]=score(a,id);
    }
    Polynomial best=coordinates;
    for (int depth=0;depth<2;++depth) {
        std::set<Id> next;
        for (Id id : front) {
            if (!visited.insert(id).second) continue;
            for (Id alt : rewrites(a,id)) {
                Id projected=Expansion(a,order).run(alt);
                Polynomial row;
                accumulate(a,row,projected);
                accumulate(a,row,id,-1);
                if (row.empty()) continue;
                // Different exchange orders often give the same rational row.
                const mpq_class leading=row.begin()->second;
                for (auto& [key,c] : row) {
                    c/=leading;
                    if (!visited.count(key)) next.insert(key);
                    if (!weights.count(key)) weights[key]=score(a,key);
                }
                if (!seenRows.insert(row).second) continue;
                rows.push_back(std::move(row));
                if (rows.size()>=1024) break;
            }
            if (rows.size()>=1024) break;
        }
        if (rows.empty()) break;
        best=reduceTensorSupport(best,rows,weights);
        if (next.empty() || weights.size()>400 || rows.size()>=1024) break;
        front=std::move(next);
    }
    return polynomialExpr(a,best);
}

// Fei and Liu (arXiv:2611.10115, Sec. 3): keep a sum-denominator opaque
// and test divisibility after a numerator rewrite. Use exact rational
// coefficients; arbitrary spinor words and scalar factors can be variables.
struct MonomialOrder {
    bool operator()(const Terms& x, const Terms& y) const {
        return x.size() == y.size() ? x < y : x.size() < y.size();
    }
};
using Monomials = std::map<Terms, mpq_class, MonomialOrder>;

Monomials monomials(Algebra& a, Id expanded) {
    Monomials polynomial;
    const auto& sum = a.node(expanded);
    auto insert = [&](Id term) {
        Terms factors;
        mpq_class coefficient = 1;
        auto append = [&](auto& self, Id f, int copies) -> void {
            const auto& n = a.node(f);
            if (n.head == "Times") {
                for (Id child : n.args) self(self, child, copies);
                return;
            }
            const int power = n.head == "Power" && n.args.size() == 2 ? a.leg(n.args[1]) : 0;
            if (power) {
                if (power > 64 / copies) throw TooLarge{};
                self(self, n.args.front(), copies * power);
                return;
            }
            mpq_class literal;
            if (a.number(f, literal)) {
                if (copies > 1) a.number(a.pow(f,copies),literal);
                coefficient *= literal;
                return;
            }
            if (factors.size() + copies > 64) throw TooLarge{};
            factors.insert(factors.end(), copies, f);
        };
        append(append,term,1);
        std::sort(factors.begin(), factors.end());
        if ((polynomial[factors] += coefficient) == 0) polynomial.erase(factors);
    };
    if (sum.head == "Plus") {
        if (sum.args.size() > 128) throw TooLarge{};
        for (Id term : sum.args) insert(term);
    } else insert(expanded);
    return polynomial;
}

std::optional<Id> exact_quotient(Algebra& a, Monomials remainder, const Monomials& divisor) {
    const auto& [leading, coefficient] = *divisor.rbegin();
    Terms quotient;
    size_t work = 0;
    while (!remainder.empty()) {
        const auto& [term, value] = *remainder.rbegin();
        if (!std::includes(term.begin(), term.end(), leading.begin(), leading.end()) ||
            (work += divisor.size()) > 1024 || remainder.size() > 256) return {};
        Terms factor;
        std::set_difference(term.begin(), term.end(), leading.begin(), leading.end(), std::back_inserter(factor));
        const mpq_class scale = value / coefficient;
        for (const auto& [monomial, c] : divisor) {
            Terms product;
            std::merge(factor.begin(), factor.end(), monomial.begin(), monomial.end(), std::back_inserter(product));
            if ((remainder[product] -= scale*c) == 0) remainder.erase(product);
        }
        quotient.push_back(a.mul({a.exact(scale), a.mul(factor)}));
    }
    return a.add(std::move(quotient));
}

// Work only on an existing denominator. Schouten, momentum conservation and
// the endpoint Dirac equations may temporarily enlarge a numerator. Never
// return an exploratory state: a zero polynomial remainder is required.
std::optional<Id> cancel_sum_pole(Algebra& a, Id numerator, Id pole) {
    const auto& base = a.node(pole);
    Id expanded = pole;
    if (base.head == "SpinorChain" && base.args.size() == 3) {
        const auto& p = a.node(base.args[1]);
        if (p.head != "Mom" || p.args.size() != 1 || a.node(p.args.front()).head != "Multiparticle") return {};
        expanded = projectChain(a, pole, static_cast<unsigned>(a.masses().size()));
    }
    if (a.node(expanded).head != "Plus") return {};
    try {
        const auto divisor = monomials(a, Expansion(a, -1, 32, 256).run(expanded));
        if (divisor.size() < 2) return {};
        if (a.node(numerator).head != "Plus") numerator = Expansion(a,-1,128).run(numerator);
        auto polynomial = monomials(a,numerator);
        if (auto result = exact_quotient(a,polynomial,divisor)) return result;
        const auto& sum = a.node(numerator);
        if (sum.head != "Plus" || sum.args.size() > 8 || a.cost(numerator) > 320) return {};
        // Remove spectators before choosing rewrites. In particular, a
        // power of a product and a product of bracket powers should start
        // the same search. Retain the exact spectator in the quotient.
        Terms common = polynomial.begin()->first;
        for (const auto& entry : polynomial) {
            Terms remaining;
            std::set_intersection(common.begin(),common.end(),entry.first.begin(),entry.first.end(),
                                  std::back_inserter(remaining));
            common = std::move(remaining);
            if (common.empty()) break;
        }
        const Id spectator = a.mul(common);
        Terms active;
        for (const auto& [monomial,coefficient] : polynomial) {
            Terms factors;
            std::set_difference(monomial.begin(),monomial.end(),common.begin(),common.end(),
                                std::back_inserter(factors));
            factors.push_back(a.exact(coefficient));
            active.push_back(a.mul(std::move(factors)));
        }
        numerator = a.add(std::move(active));
        using FrontierKey = std::pair<Rank,Id>;
        std::set<FrontierKey> frontier{{{score(a,numerator), a.cost(numerator)},numerator}};
        std::unordered_set<Id> seen{numerator};
        size_t moves = 0;
        for (unsigned step = 0; step < 8 && !frontier.empty(); ++step) {
            const Id current = frontier.begin()->second;
            frontier.erase(frontier.begin());
            Polynomial terms;
            accumulate(a,terms,current);
            for (const auto& [unit,c] : terms) {
                for (Id alternative : rewrites(a,unit)) {
                    if (++moves > 64) return {};
                    Polynomial next = terms;
                    next.erase(unit);
                    Polynomial replacement;
                    accumulate(a,replacement,alternative);
                    for (const auto& [monomial,k] : replacement)
                        if ((next[monomial] += c*k) == 0) next.erase(monomial);
                    if (next.size() > 12) continue;
                    const Id candidate = polynomialExpr(a,next);
                    if (!seen.insert(candidate).second) continue;
                    if (auto result = exact_quotient(a,monomials(a,candidate),divisor))
                        return a.mul({spectator,*result});
                    frontier.insert({{score(a,candidate),a.cost(candidate)},candidate});
                }
            }
        }
    } catch (const TooLarge&) {
        // The unmodified rational expression remains available to collection.
    }
    return {};
}

// The expanded numerator only changes basis through a one-insertion chain.
// All pivots lead to the same state for a pure bracket polynomial.
bool has_projectable_word(const Algebra& a, Id id) {
    const auto& n = a.node(id);
    if (n.head == "SpinorChain") return n.args.size() == 3;
    if (n.head == "Power" && n.args.size() == 2)
        return a.leg(n.args[1]) && has_projectable_word(a,n.args[0]);
    if (n.head != "Plus" && n.head != "Times") return false;
    return std::any_of(n.args.begin(),n.args.end(),[&](Id child){ return has_projectable_word(a,child); });
}

// Two rewrites can cost terms separately and simplify the numerator together.
// Index the current identities by their off-support monomials. Combining two
// rows at the exact ratio that cancels a shared monomial avoids exploring
// either enlarged polynomial. The ordinary descent has already built the rows.
Id paired_rewrites(Algebra& a, Id expanded, const Relations& relations) {
    const auto& sum = a.node(expanded);
    if (sum.head != "Plus" || sum.args.size() > 12) return expanded;
    Polynomial source;
    accumulate(a, source, expanded);
    struct Entry { const Polynomial* row; Id origin; };
    std::map<Id,std::vector<Entry>> by_missing;
    std::unordered_map<Id,std::size_t> weights;
    auto weight = [&](Id term) {
        auto [at,fresh] = weights.try_emplace(term);
        if (fresh) at->second = score(a,term);
        return at->second;
    };
    unsigned pairs = 0;
    Id best = expanded;
    auto best_score = score(a, expanded);
    for (const auto& [origin, value] : source) {
        auto available = relations.find(origin);
        if (available == relations.end()) continue;
        for (const auto& row : available->second) {
            if (row.size() > 5 || !row.count(origin)) continue;
            for (const auto& [missing, coefficient] : row) {
                if (source.count(missing)) continue;
                auto& previous = by_missing[missing];
                for (const auto& other : previous) {
                    if (other.origin == origin) continue;
                    if (++pairs > 64) return best;
                    Polynomial direction = row;
                    const mpq_class scale = -coefficient / other.row->at(missing);
                    for (const auto& [id, c] : *other.row)
                        if ((direction[id] += scale*c) == 0) direction.erase(id);
                    auto first = direction.find(origin);
                    if (first == direction.end()) continue;
                    const mpq_class factor = -value / first->second;
                    Polynomial result = source;
                    for (const auto& [id,c] : direction)
                        if ((result[id] += factor*c) == 0) result.erase(id);
                    std::size_t cost = result.empty() ? 1 : 0;
                    for (const auto& entry : result) {
                        cost = std::min(maxScore,cost + weight(entry.first));
                        if (cost >= best_score) break;
                    }
                    if (cost < best_score) {
                        best_score = cost;
                        best = polynomialExpr(a,result);
                    }
                }
                previous.push_back({&row,origin});
            }
        }
    }
    return best;
}

// An exchange diagram's different propagators can favour different momentum
// bases. Group by inverse spectators, keeping external-mass powers inside a
// group because the Dirac equation can change those powers.
Id bestGroup(Algebra& a, Id group) {
    Relations relations;
    std::unordered_set<Id> expanded_states, seen;
    Id best=group;
    Rank rank{score(a,group),a.cost(group)};
    auto consider = [&](Id expanded) {
        const auto complexity=score(a,expanded);
        if (complexity>rank.first) return;
        Id candidate=factor(a,expanded);
        Rank candidateRank{complexity,a.cost(candidate)};
        if (candidateRank<rank) {
            best=candidate;
            rank=candidateRank;
        }
    };
    unsigned count=static_cast<unsigned>(a.masses().size());
    const int last_basis = has_projectable_word(a, group) ? static_cast<int>(count) : -1;
    for (int basis=-1; basis<=last_basis; ++basis) {
        try {
            Id expanded=basis<0 ? group : Expansion(a,basis).run(group);
            if (!expanded_states.insert(expanded).second) continue;
            Id contracted=reduceSpinor(a,expanded);
            if (expanded!=contracted) expanded=Expansion(a,-1).run(contracted);
            if (seen.insert(expanded).second) consider(sparseDescent(a,expanded,relations));
        } catch (const TooLarge&) {
            // A different elimination order may generate fewer terms.
        }
    }
    if (a.shells().empty() && !relations.empty()) {
        try {
            const Id expanded = best == group ? group : Expansion(a,-1,12).run(best);
            const Id paired = paired_rewrites(a,expanded,relations);
            if (paired != expanded) consider(paired);
        } catch (const TooLarge&) {
            // The best previously measured numerator remains available.
        }
    }
    if (coherentTensor(a,group)) {
        for (unsigned pivot=0; pivot<count; ++pivot) {
            try {
                Id expanded=Expansion(a,-1).run(best);
                consider(tensorSupport(a,expanded,pivot));
            } catch (const TooLarge&) {
                // Other completed frames remain usable when this one expands too far.
            }
        }
    }
    return best;
}

} // namespace

std::optional<Id> expand_current_products(Algebra& a, Id root) {
    try {
        return Expansion(a, -1).run(root);
    } catch (const TooLarge&) {
        return std::nullopt;
    }
}

Id collectCandidate(Algebra& a, Id input) {
    if (a.masses().size()>12) return input;
    try {
        Id initial=Expansion(a,-1).run(input);
        const auto& sum=a.node(initial);
        if (sum.head!="Plus") return input;
        std::map<Terms,Terms> groups;
        for (Id term : sum.args) {
            const auto& t=a.node(term);
            Terms numerator, inverses;
            for (Id f : (t.head=="Times" ? t.args : Terms{term})) {
                const auto& n=a.node(f);
                if (n.head=="Power" && n.args.size()==2 && !a.leg(n.args[1]) &&
                    std::find(a.masses().begin(),a.masses().end(),n.args[0])==a.masses().end())
                    inverses.push_back(f);
                else numerator.push_back(f);
            }
            groups[inverses].push_back(a.mul(std::move(numerator)));
        }
        if (groups.size()>64) return input;
        Terms results;
        std::unordered_map<Id,Id> reduced_groups;
        for (const auto& [inverses, terms] : groups) {
            const Id numerator = a.add(terms);
            auto [at,fresh] = reduced_groups.try_emplace(numerator);
            if (fresh) at->second = bestGroup(a,numerator);
            const Id reduced = at->second;
            Id best = a.mul({a.mul(inverses),reduced});
            if (a.shells().empty()) {
                Id active_numerator = numerator;
                Terms remaining;
                for (size_t i = 0; i < inverses.size(); ++i) {
                    const auto& power = a.node(inverses[i]);
                    if (power.args[1] != a.integer(-1)) continue;
                    const Id pole = power.args.front();
                    const auto& name = a.node(pole).head;
                    if (name != "Plus" && name != "SpinorChain") continue;
                    auto quotient = cancel_sum_pole(a,active_numerator,pole);
                    if (!quotient) continue;
                    if (remaining.empty()) remaining = inverses;
                    remaining[i] = a.integer(1);
                    const Id candidate = a.mul({a.mul(remaining),*quotient});
                    auto rank = [&](Id id) { return Rank{score(a,Expansion(a,-1).run(id)),a.cost(id)}; };
                    try {
                        if (rank(candidate) < rank(best)) {
                            best = candidate;
                            active_numerator = *quotient;
                            continue;
                        }
                    } catch (const TooLarge&) {
                        // Retain the measured result from this denominator group.
                    }
                    remaining[i] = inverses[i];
                }
            }
            results.push_back(best);
        }
        Id candidate=a.add(std::move(results));
        if (a.node(candidate).head=="Plus") candidate=factor(a,candidate);
        Rank next{score(a,Expansion(a,-1).run(candidate)),a.cost(candidate)};
        Rank old{score(a,initial),a.cost(input)};
        if (next<old) {
            // Collection can expose contractions and common factors inside
            // the accepted form. One local pass avoids another basis search.
            Id polished=a.simplify(candidate);
            if (polished!=candidate) {
                try {
                    Rank finalRank{score(a,Expansion(a,-1).run(polished)),a.cost(polished)};
                    if (finalRank<next) return polished;
                } catch (const TooLarge&) {
                    // Keep the measured improvement made before polishing.
                }
            }
            return candidate;
        }
    } catch (const TooLarge&) {
        return input;
    }
    return input;
}
// Collect shared scalar factors inside existing sums as well as at the root.
// Ordered chains, color tensors and reciprocal factors are opaque.
Id collect_scalar_factors(Algebra &a, Id input, unsigned max_passes) {
  // A large printed formula can have a small number of distinct subcurrents.
  // Limit actual factoring work on such formulas, counting the factors
  // inspected in each sum. A memo hit reuses the already factored subtree.
  std::size_t remaining = 100000;
  auto budget = a.cost(input) > 24000 ? &remaining : nullptr;
  std::unordered_map<Id, Id> cache;
  auto visit = [&](auto &self, Id id) -> Id {
    if (auto at = cache.find(id); at != cache.end())
      return at->second;
    if (budget && !remaining) return id;
    const auto &n = a.node(id);
    Id result = id;
    if (n.head == "Times" || n.head == "Plus") {
      Terms args;
      for (Id k : n.args)
        args.push_back(self(self, k));
      result = n.head == "Times" ? a.mul(args) : factor(a, a.add(args), 0, budget);
    } else if (n.head == "Power" && n.args.size() == 2 && a.leg(n.args[1])) {
      result = a.pow(self(self, n.args[0]), a.leg(n.args[1]));
    }
    return cache.emplace(id, result).first->second;
  };
  // Factoring at a parent can expose another common factor inside the
  // newly created sum. Each accepted pass lowers the leaf count and keeps or
  // improves the weighted score. All passes share the same traversal budget.
  // Distribution and literal common-factor extraction preserve every
  // coefficient in a Laurent polynomial. Its fully expanded weighted score
  // is therefore identical before and after factoring. The score evaluator
  // treats powers of composite polynomials differently, so retain the exact
  // comparison if either expression contains such a power.
  std::unordered_map<Id, bool> laurent_cache;
  auto laurent = [&](auto &self, Id id) -> bool {
    if (auto it = laurent_cache.find(id); it != laurent_cache.end())
      return it->second;
    const auto &n = a.node(id);
    bool value = true;
    if (n.head == "Plus" || n.head == "Times") {
      value = std::all_of(n.args.begin(), n.args.end(), [&](Id f) { return self(self, f); });
    } else if (n.head == "Power" && n.args.size() == 2) {
      const auto &base = a.node(n.args[0]);
      value = base.head != "Plus" && base.head != "Times";
      if (base.head == "Power") {
        mpq_class radicand, exponent;
        value = base.args.size() == 2 && a.number(base.args[0], radicand) &&
                radicand > 0 && a.number(base.args[1], exponent) && exponent.get_den() != 1;
      }
    }
    return laurent_cache.emplace(id, value).first->second;
  };
  Id best = input;
  std::optional<std::size_t> weight;
  for (unsigned pass = 0; pass < max_passes && (!budget || remaining); ++pass) {
    cache.clear();
    const auto candidate = visit(visit, best);
    if (a.cost(candidate) >= a.cost(best)) break;
    if (a.cost(best) >= maxTerms && laurent(laurent, best) && laurent(laurent, candidate)) {
      best = candidate;
      continue;
    }
    try {
      if (!weight) weight = expression_complexity(a, best);
      auto candidate_weight = expression_complexity(a, candidate);
      if (candidate_weight > *weight) break;
      best = candidate;
      weight = candidate_weight;
    } catch (const std::length_error &) {
      break;
    } catch (const std::overflow_error &) {
      break;
    }
  }
  return best;
}
namespace {
// For a single existing propagator d, carry both F and the pole-free numerator
// d F. A sum can use a common denominator even across nested sums. A product
// can cancel d against a spectator without distributing any spinor expression.
struct fraction_forms {
    Id value, numerator;
    unsigned order;
};

class simple_fraction {
    Algebra& a;
    const Id pole, inverse;
    std::unordered_map<Id,fraction_forms> memo;
public:
    simple_fraction(Algebra& a, Id pole) : a(a), pole(pole), inverse(a.pow(pole,-1)) {}
    fraction_forms visit(Id id) {
        if (auto it = memo.find(id); it != memo.end()) return it->second;
        const auto& n = a.node(id);
        fraction_forms out{id, a.mul({pole,id}), 0};
        if (id == inverse) {
            out = {id,a.integer(1),1};
        } else if (n.head == "Power" && n.args.size() == 2 && n.args.front() == pole && !a.leg(n.args.back())) {
            // Fractional and higher-order poles are outside this identity.
            out.order = 2;
        } else if (n.head == "Plus" || n.head == "Times") {
            Terms values, numerators;
            std::size_t carrier = 0;
            for (Id child : n.args) {
                const auto item = visit(child);
                if (item.order) carrier = values.size();
                values.push_back(item.value);
                numerators.push_back(item.numerator);
                out.order = n.head == "Plus" ? std::max(out.order,item.order)
                                            : std::min(2u,out.order + item.order);
            }
            if (out.order == 1) {
                out.value = a.call(n.head,values);
                if (n.head == "Plus") {
                    out.numerator = a.add(std::move(numerators));
                } else {
                    values[carrier] = numerators[carrier];
                    out.numerator = a.mul(std::move(values));
                }
                Id fraction = a.mul({inverse,out.numerator});
                if (a.cost(fraction) < a.cost(out.value)) out.value = fraction;
            }
        }
        return memo.emplace(id,out).first->second;
    }
};
} // namespace

Id collect_simple_fractions(Algebra& a, Id input) {
    if (a.cost(input) < 50 || a.cost(input) > 16000) return input;
    std::set<Id> poles;
    std::unordered_set<Id> seen;
    Terms pending{input}, spectators;
    bool has_sum = false;
    while (!pending.empty()) {
        const auto id = pending.back();
        pending.pop_back();
        if (!seen.insert(id).second) continue;
        const auto& n = a.node(id);
        if (n.head == "Plus" || n.head == "Times") {
            has_sum |= n.head == "Plus";
            pending.insert(pending.end(),n.args.begin(),n.args.end());
        } else if (n.head == "Power" && n.args.size() == 2 &&
                   a.node(n.args[0]).head == "PropDen" && a.node(n.args[1]).head == "-1") {
            poles.insert(n.args[0]);
        } else if (n.compound && n.head != "PropDen") {
            spectators.insert(spectators.end(),n.args.begin(),n.args.end());
        }
    }
    if (!has_sum || poles.empty()) return input;
    // A pole inside an opaque coefficient, power or reciprocal sum might
    // have higher order. Leave this particular denominator in its input form.
    const auto arithmetic_nodes = seen.size();
    seen.clear();
    while (!spectators.empty() && !poles.empty()) {
        const auto id = spectators.back();
        spectators.pop_back();
        if (!seen.insert(id).second) continue;
        const auto& n = a.node(id);
        if (n.head == "PropDen") poles.erase(id);
        else spectators.insert(spectators.end(),n.args.begin(),n.args.end());
    }
    // Bound work by distinct arithmetic nodes, rather than printed term count.
    if (poles.empty() || arithmetic_nodes * poles.size() > 24000) return input;
    Id best = input;
    for (Id pole : poles) {
        auto choice = simple_fraction(a,pole).visit(best);
        if (choice.order == 1 && a.cost(choice.value) < a.cost(best)) best = choice.value;
    }
    if (best != input) {
        // A shared denominator can expose a second common scalar factor.
        // Keep the fraction improvement even if the extra factoring loses.
        try {
            const auto limit = expression_complexity(a,input);
            const Id factored = collect_scalar_factors(a,best,3);
            if (a.cost(factored) < a.cost(best) && expression_complexity(a,factored) <= limit)
                return factored;
            if (expression_complexity(a,best) <= limit) return best;
        } catch (const std::length_error&) {
            return input;
        } catch (const std::overflow_error&) {
            return input;
        }
    }
    return input;
}

// A fit to independent residues can leave the same coefficient written with
// several factorizations of masses and couplings. Group equal monomials with
// exact rational arithmetic. Keep an improvement only if both size measures
// agree, and bound the size of every trial before distributing products.
Id collect_parameter_monomials(Algebra& a, Id input) {
    if (a.cost(input)>50000) return input;
    try {
        Id normalized=normalize_parameter_powers(a,input);
        if (normalized==input) return input;
        Id best=input;
        auto consider=[&](Id candidate) {
            if (a.cost(candidate)<a.cost(best) &&
                expression_complexity(a,candidate)<=expression_complexity(a,best)) best=candidate;
        };
        consider(normalized);
        Id expanded=Expansion(a,-1,4096,150000).run(normalized);
        expanded=normalize_parameter_powers(a,expanded);
        expanded=Expansion(a,-1,4096,150000).run(expanded);
        std::size_t work=250000;
        Id candidate=factor(a,expanded,0,&work);
        candidate=collect_scalar_factors(a,candidate,3);
        consider(candidate);
        return best;
    } catch (const TooLarge&) {
        return input;
    } catch (const std::length_error&) {
        return input;
    } catch (const std::overflow_error&) {
        return input;
    }
}

std::size_t expression_complexity(const Algebra& source, Id root) {
    Algebra trial(&source);
    try {
        auto expanded = Expansion(trial, -1, scoreTerms, scoreProducts, scorePower).run(root);
        if (expanded == trial.integer(0)) return 0;
        auto result = score(trial, expanded);
        if (result >= maxScore) throw std::overflow_error("expression complexity exceeds the numeric range");
        return result;
    } catch (const TooLarge&) {
        throw std::length_error("complexity expansion exceeds the monomial budget");
    }
}

// A propagator has unit branch count and zero numerator momentum degree.
// Distinct monomials in these formal variables cannot cancel each other.
// Expand each coefficient separately to keep large reported scores exact.
namespace {
class PropagatorCoefficients {
    using Blocks = std::map<Id, Id>;
    Algebra a;
    const Id one;
    std::unordered_map<Id, Blocks> memo;
    std::size_t work = 0;
    static constexpr std::size_t max_blocks = 20000;

    const Blocks& split(Id id) {
        if (auto it = memo.find(id); it != memo.end()) return it->second;
        const auto& n = a.node(id);
        Blocks result;
        if (n.head == "PropDen") {
            result.emplace(id, one);
        } else if (n.head == "Plus") {
            std::map<Id, Terms> sums;
            for (Id term : n.args) {
                for (auto [key, coeff] : split(term)) sums[key].push_back(coeff);
                if (sums.size() > max_blocks) throw TooLarge{};
            }
            for (auto& [key, terms] : sums) result.emplace(key, a.add(std::move(terms)));
            if (sums.empty()) result.emplace(one, a.integer(0));
        } else if (n.head == "Times") {
            result.emplace(one, one);
            for (Id factor : n.args) {
                const auto& other = split(factor);
                if (other.size() > max_blocks / result.size() ||
                    (work += other.size() * result.size()) > 4000000) throw TooLarge{};
                std::map<Id, Terms> sums;
                for (auto [i, u] : result)
                    for (auto [j, v] : other)
                        sums[a.mul({i, j})].push_back(a.mul({u, v}));
                result.clear();
                for (auto& [key, terms] : sums) result.emplace(key, a.add(std::move(terms)));
            }
        } else if (n.head == "Power" && n.args.size() == 2) {
            const auto base = n.args.front();
            const auto& head = a.node(base).head;
            mpq_class exponent;
            const bool integer = a.number(n.args[1], exponent) && exponent.get_den() == 1 &&
                                 exponent.get_num().fits_slong_p();
            if (head == "PropDen" && integer) {
                result.emplace(a.pow(base, exponent.get_num().get_si()), one);
            } else {
                // Inverses of compound polynomials can absorb grouped factors.
                // Leave such rational normal forms to the ordinary expansion.
                mpq_class constant, inner_exponent;
                const auto& inner = a.node(base);
                const bool scalar_power = head == "Power" && inner.args.size() == 2 &&
                    a.number(inner.args[0], constant) && constant > 0 && a.number(inner.args[1], inner_exponent);
                if (head == "PropDen" || (head == "Power" && !scalar_power) ||
                    ((head == "Plus" || head == "Times") &&
                     (!integer || exponent <= 0 || split(base).size() != 1 ||
                      split(base).begin()->first != one))) throw TooLarge{};
                result.emplace(one, id);
            }
        } else {
            result.emplace(one, id);
        }
        return memo.emplace(id, std::move(result)).first->second;
    }

  public:
    explicit PropagatorCoefficients(const Algebra& source) : a(&source), one(a.integer(1)) {}
    std::size_t score(Id id) {
        const auto& blocks = split(id);
        if (blocks.size() <= 1) throw TooLarge{};
        std::unordered_map<Id, std::size_t> measured;
        std::size_t total = 0;
        for (const auto& entry : blocks) {
            auto [it, fresh] = measured.try_emplace(entry.second);
            if (fresh) it->second = expression_complexity(a, entry.second);
            if (it->second >= maxScore - total) throw std::overflow_error("expression complexity overflow");
            total += it->second;
        }
        return total;
    }
};

// Stream the final products in a common Laurent order. All copies of a
// monomial, even those from different summands, then arrive consecutively.
// We only store the two input polynomials and one key per product row.
class ProductScore {
    using Powers = std::vector<std::pair<Id, long>>;
    struct Term { Powers powers; mpq_class coefficient = 1; };
    using Polynomial = std::vector<Term>;

    // Lexicographic order on exponent vectors, including implicit zeros.
    // Multiplying an entire row by the same monomial preserves this order.
    static bool less(const Powers& x, const Powers& y) {
        std::size_t i = 0;
        while (i < x.size() && i < y.size() && x[i] == y[i]) ++i;
        if (i == x.size() && i == y.size()) return false;
        if (i == y.size() || (i < x.size() && x[i].first < y[i].first)) return x[i].second < 0;
        if (i == x.size() || y[i].first < x[i].first) return y[i].second > 0;
        return x[i].second < y[i].second;
    }

    struct Row {
        const Term *left, *right, *end;
        Powers key;
        bool operator<(const Row& other) const { return less(other.key, key); }
        void update_key() {
            key.clear();
            auto i = left->powers.begin(), j = right->powers.begin();
            while (i != left->powers.end() || j != right->powers.end()) {
                if (j == right->powers.end() || (i != left->powers.end() && i->first < j->first))
                    key.push_back(*i++);
                else if (i == left->powers.end() || j->first < i->first)
                    key.push_back(*j++);
                else {
                    long e;
                    if (__builtin_add_overflow(i->second, j->second, &e)) throw TooLarge{};
                    if (e) key.emplace_back(i->first, e);
                    ++i;
                    ++j;
                }
            }
        }
    };

    Algebra a;
    Expansion expand;
    std::unordered_map<Id, Polynomial> polynomials;
    std::vector<Row> rows;
    std::size_t stored = 0;
    std::unordered_map<std::uint64_t, Measure> weights;

    Term monomial(Id term) const {
        Term t;
        auto factor = [&](Id f) {
            mpq_class value;
            if (a.number(f, value)) { t.coefficient *= value; return; }
            const auto& n = a.node(f);
            long e = 1;
            if (n.head == "Power" && n.args.size() == 2 && a.number(n.args[1], value) && value.get_den() == 1) {
                if (!value.get_num().fits_slong_p()) throw TooLarge{};
                e = value.get_num().get_si();
                f = n.args[0];
                // Keep inverse sums and products indivisible, as in Expansion.
                // A positive grouped product could flatten after cancellation.
                if (e > 0 && a.node(f).head == "Times") throw TooLarge{};
            }
            t.powers.emplace_back(f, e);
        };
        const auto& n = a.node(term);
        if (n.head == "Times") for (auto f : n.args) factor(f);
        else factor(term);
        std::sort(t.powers.begin(), t.powers.end());
        return t;
    }

    std::size_t width(Id i) const {
        const auto& n = a.node(i);
        return n.head == "Plus" ? n.args.size() : 1;
    }
    const Polynomial& terms(Id id) {
        auto [it, fresh] = polynomials.try_emplace(id);
        if (!fresh) return it->second;
        auto& result = it->second;
        if (width(id) > scoreTerms - stored) throw TooLarge{};
        stored += width(id);
        const auto& n = a.node(id);
        if (n.head == "Plus") {
            result.reserve(n.args.size());
            for (auto t : n.args) result.push_back(monomial(t));
        } else if (id != a.integer(0)) result.push_back(monomial(id));
        std::sort(result.begin(), result.end(), [](const Term& x, const Term& y) {
            return less(x.powers, y.powers);
        });
        return result;
    }

    void add(Id id) {
        Id x = a.integer(1), y = x;
        const auto& n = a.node(id);
        if (n.head == "Times") {
            // Assign the widest factors first. Keep a large input sum on
            // its own when the remaining factors make a smaller polynomial.
            Terms factors;
            for (auto child : n.args) factors.push_back(expand.run(child));
            std::stable_sort(factors.begin(), factors.end(), [&](Id u, Id v) {
                return width(u) > width(v);
            });
            for (auto factor : factors) {
                if (width(x) > width(y)) std::swap(x, y);
                x = expand.product(x, factor);
            }
        } else x = expand.run(id);
        const auto* p = &terms(x);
        const auto* q = &terms(y);
        if (p->empty() || q->empty()) return;
        if (p->size() > q->size()) std::swap(p, q);
        expand.charge(p->size(), q->size());
        if (p->size() > scoreTerms - rows.size()) throw TooLarge{};
        for (const auto& t : *p) {
            rows.push_back({&t, q->data(), q->data() + q->size(), {}});
            rows.back().update_key();
        }
    }

    std::size_t weight(const Powers& key) {
        Measure w;
        for (auto [base, e] : key) if (e > 0) {
            if (e > std::numeric_limits<int>::max()) throw TooLarge{};
            auto [it, fresh] = weights.try_emplace((std::uint64_t(base) << 32) | std::uint32_t(e));
            if (fresh) it->second = measure(a, a.pow(base, e));
            w.branches = cappedMul(w.branches, it->second.branches);
            w.degree = std::min(maxScore, w.degree + it->second.degree);
        }
        return cappedMul(w.branches, 1 + cappedMul(4, w.degree));
    }

  public:
    explicit ProductScore(const Algebra& source) : a(&source), expand(a, -1, scoreTerms, scoreProducts, scorePower) {}
    std::size_t score(Id root) {
        const auto& n = a.node(root);
        if (n.head == "Plus") for (auto t : n.args) add(t);
        else add(root);
        std::make_heap(rows.begin(), rows.end());
        Powers key;
        mpq_class coefficient;
        std::size_t result = 0;
        while (!rows.empty()) {
            key = rows.front().key;
            coefficient = 0;
            do {
                std::pop_heap(rows.begin(), rows.end());
                auto& row = rows.back();
                coefficient += row.left->coefficient * row.right->coefficient;
                if (++row.right == row.end) rows.pop_back();
                else {
                    row.update_key();
                    std::push_heap(rows.begin(), rows.end());
                }
            } while (!rows.empty() && key == rows.front().key);
            if (coefficient != 0) result += weight(key);
            if (result >= maxScore) throw std::overflow_error("expression complexity exceeds the numeric range");
        }
        return result;
    }
};
} // namespace

std::size_t reported_expression_complexity(const Algebra& a, Id id) {
    try {
        return expression_complexity(a, id);
    } catch (const std::length_error&) {
        // Try the cheaper coefficient split before merging general products.
    }
    try {
        return PropagatorCoefficients(a).score(id);
    } catch (const TooLarge&) {
        // The expression has no useful propagator partition.
    } catch (const std::length_error&) {
        // A coefficient itself exceeds the ordinary expansion budget.
    }
    try {
        return ProductScore(a).score(id);
    } catch (const TooLarge&) {
        throw std::length_error("complexity expansion exceeds the monomial budget");
    }
}
} // namespace hepcat
