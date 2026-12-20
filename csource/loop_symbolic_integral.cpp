#include "loop_symbolic_integral.hpp"
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <unordered_set>

namespace hepcat::loop_sewing::integral {
namespace {

void require(bool ok,const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}

// d_u^k d_v^k / k! acting on u^i v^j, before the remaining powers
// are evaluated at the translated loop center.
std::vector<mpz_class> contractions(unsigned i,unsigned j) {
    std::vector<mpz_class> out{1};
    for (unsigned k=0;k<std::min(i,j);++k)
        out.emplace_back(out.back()*(i-k)*(j-k)/(k+1));
    return out;
}

struct radial_table {
    std::vector<mpz_class> factorial{1};
    std::vector<mpq_class> harmonic{0};
    void extend(unsigned k) {
        for (unsigned j=factorial.size();j<=k;++j) {
            factorial.emplace_back(factorial.back()*j);
            harmonic.emplace_back(harmonic.back()+mpq_class(1,j));
        }
    }
};
} // namespace

symbolic_result symbolic_moment(Algebra& a,const std::map<powers,Id>& numerator,
        const std::vector<std::array<Id,4>>& shifts,const std::vector<Id>& mass_squared,
        Id scale_squared) {
    const auto n=shifts.size();
    require(n && n<=64 && n==mass_squared.size(),"Expected 1 to 64 shifts and matching squared masses");
    const auto original=a.size();
    std::unordered_set<Id> visited;
    auto check=[&](auto&& self,Id k)->void {
        require(k<original,"Invalid input node in loop integral");
        if (!visited.insert(k).second) return;
        const auto& node=a.node(k);
        require(node.head!="LoopX" && node.head!="LoopSimplex",
                "Input contains a bound simplex variable or a nested integral");
        for (auto child:node.args) self(self,child);
    };
    check(check,scale_squared);
    mpq_class r;
    require(!a.number(scale_squared,r) || r>0,"Expected positive squared scale");
    for (auto k:mass_squared) {
        check(check,k);
        require(!a.number(k,r) || r>=0,"Expected nonnegative squared mass");
    }
    for (const auto& q:shifts) for (auto k:q) check(check,k);
    for (const auto& [e,k]:numerator) {
        check(check,k);
        require(std::accumulate(e.begin(),e.begin()+5,0ULL)<=1024,
                "Spinor polynomial rank exceeds symbolic contraction limit");
    }

    const Id zero=a.integer(0),minus=a.integer(-1);
    if (numerator.empty()) return {zero,zero};
    auto neg=[&](Id k){return a.mul({minus,k});};
    auto sub=[&](Id i,Id j){return a.add({i,neg(j)});};
    std::vector<Id> x,terms;
    std::array<std::vector<Id>,4> weighted;
    std::vector<unsigned> soft(n);
    bool scaleless=true;
    for (std::size_t i=0;i<n;++i) {
        const Id m=mass_squared[i];
        x.push_back(a.call("LoopX",{a.integer(i+1)}));
        if (m!=zero) scaleless=false;
        terms.push_back(a.mul({x[i],m}));
        for (unsigned k=0;k<4;++k) weighted[k].push_back(a.mul({x[i],shifts[i][k]}));
        for (std::size_t j=0;j<i;++j) {
            std::array<Id,4> q;
            for (unsigned k=0;k<4;++k) q[k]=sub(shifts[i][k],shifts[j][k]);
            const Id d=sub(a.mul({q[0],q[3]}),a.mul({q[1],q[2]}));
            if (d!=zero) scaleless=false;
            if (n>=3 && m==zero && mass_squared[j]==zero && d==zero)
                throw std::domain_error("Collinear configuration needs explicit IR subtraction");
            soft[i]+=m==zero && d==mass_squared[j];
            soft[j]+=mass_squared[j]==zero && d==m;
            terms.push_back(a.mul({minus,x[i],x[j],d}));
        }
    }
    if (scaleless) {
        if (n==1) return {zero,zero};
        throw std::domain_error("Scaleless integral needs separate UV and IR terms");
    }
    if (*std::max_element(soft.begin(),soft.end())>=2)
        throw std::domain_error("Soft configuration needs explicit IR subtraction");

    const Id f=a.add(terms);
    std::array<Id,4> center;
    for (unsigned k=0;k<4;++k) center[k]=neg(a.add(weighted[k]));

    // Split the two commuting terms of (d00 d11 - d01 d10)^r/r!.
    // i traces of the diagonal pair and j of the other pair count each
    // contraction once. Odd powers of the orthogonal momentum average
    // to zero. A single UV pole can retain one epsilon coefficient.
    radial_table table;
    std::map<int,std::vector<Id>> pole,regular;
    for (const auto& [e,c]:numerator) {
        if (c==zero || e[4]%2 || e[5]>1) continue;
        const unsigned extra=e[4]/2;
        if (extra && e[5]) continue;
        const auto diagonal=contractions(e[0],e[3]),off=contractions(e[1],e[2]);
        for (unsigned i=0;i<diagonal.size();++i) for (unsigned j=0;j<off.size();++j) {
            const int power=2+int(i+j+extra)-int(n);
            if (power<0 && (extra || e[5])) continue;
            const unsigned traced[]={i,j,j,i};
            std::vector<Id> factors{c};
            for (unsigned k=0;k<4;++k) if (e[k]>traced[k])
                factors.push_back(a.pow(center[k],e[k]-traced[k]));
            const Id product=a.mul(factors);
            if (product==zero) continue;

            // The metric gives (-1)^j and the radial integral (-1)^(n+i+j).
            mpq_class weight=diagonal[i]*off[j];
            if ((n+i)%2) weight=-weight;
            auto append=[&](auto& groups,const mpq_class& factor) {
                if (factor!=0) groups[power].push_back(a.mul({a.exact(factor),product}));
            };
            if (power<0) {
                table.extend(-power-1);
                append(regular,weight*table.factorial[-power-1]);
                continue;
            }
            table.extend(std::max(unsigned(power),extra));
            if (power%2) weight=-weight;
            weight/=table.factorial[power];
            if (extra) {
                // (-epsilon)_extra = -epsilon (extra-1)! + O(epsilon^2).
                append(regular,-weight*table.factorial[extra-1]);
            } else if (e[5]) append(regular,weight);
            else {
                append(pole,weight);
                append(regular,weight*table.harmonic[power]);
            }
        }
    }
    auto combine=[&](const auto& groups) {
        std::vector<Id> pieces;
        for (const auto& [power,coeff]:groups) {
            const auto sum=a.add(coeff);
            if (sum!=zero) pieces.push_back(power?a.mul({a.pow(f,power),sum}):sum);
        }
        return a.add(pieces);
    };
    auto integral=[&](Id k){return k==zero?zero:a.call("LoopSimplex",{a.integer(n),k});};
    const Id uv=combine(pole);
    Id finite=combine(regular);
    if (uv!=zero) {
        const Id log=a.call("Log",{a.mul({f,a.pow(scale_squared,-1)})});
        finite=sub(finite,a.mul({uv,log}));
    }
    return {integral(uv),integral(finite)};
}

} // namespace hepcat::loop_sewing::integral
