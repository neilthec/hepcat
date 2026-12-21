#pragma once
#include "sm_dyad_moments.hpp"
#include "sm_counterterms.hpp"

namespace hepcat::sm_loop::dyad_moments {

// Scalar integral of (k.k)^traces times a product of (k.U_i).
// The first n(n+1)/2 parameters are cyclic invariants and squared
// masses. The remainder is U_i.q_j for each chord, then U_i.U_j
// for j<i. A U can itself be a spinor sandwich linear in k.
// The moment is multilinear, so no norm of any U is needed.
struct contraction {
    using R=long double;
    struct part { pair_indices index; unsigned dimension; long long weight; word factors; };
    std::vector<part> pieces;
    unsigned legs,linear,degree;
    contraction(unsigned n,unsigned traces,unsigned l):legs(n),linear(l),degree(2*traces+l) {
        if (n<2 || n>4 || traces>3 || l>7 || degree>7)
            throw std::invalid_argument("Invalid degree of contracted loop moment");
        integrate builder;
        for (unsigned j=1;j<n;++j) builder.chords.push_back(basis(j));
        std::vector<label> slots(traces,0);
        for (unsigned i=0;i<l;++i) slots.push_back(n+i);
        for (const auto& [f,w]:builder.project(slots))
            pieces.push_back({f.index,f.dimension,w,f.external});
    }
    ct_value apply(const pair_moments& moments,bool dual,const std::vector<R>& inv,
                   const std::vector<R>& products,ct_value::number* ir2=nullptr) const {
        const unsigned n=legs;
        if (n!=moments.legs || inv.size()!=n*(n-1)/2 ||
            products.size()!=linear*(2*n+linear-3)/2)
            throw std::invalid_argument("Wrong number of contracted moment inputs");
        R gram[11][11]{};
        auto square=[&](unsigned i,unsigned j) {
            if (i==j) return R(0);
            if (j==i+1) return inv[i];
            if (!i && j==n-1) return inv[n-1];
            return inv[n+i];
        };
        for (unsigned i=1;i<n;++i) for (unsigned j=i;j<n;++j)
            gram[i][j]=(square(0,i)+square(0,j)-square(i,j))/2;
        unsigned at=0;
        for (unsigned i=n;i<n+linear;++i) for (unsigned j=1;j<i;++j)
            gram[j][i]=products[at++];
        ct_value sum;
        for (const auto& t:pieces) {
            const auto& c=moments.at(t.index);
            if (!ir2 && c.double_pole!=ct_value::number{})
                throw std::domain_error("Double pole in massive open-line integral");
            R w=std::ldexp(R(t.weight),2*t.dimension);
            for (auto [i,j]:t.factors) w*=gram[i][j];
            const R d=dual?0.L:t.dimension;
            if (ir2) *ir2+=w*c.double_pole;
            sum.uv+=w*c.uv;
            sum.ir+=w*(c.ir-d/2.L*c.double_pole);
            sum.finite+=w*(c.finite-d/2.L*(c.uv+c.ir)+d*(d-1)/8.L*c.double_pole);
        }
        return sum;
    }
};
inline const contraction& projector(unsigned n,unsigned traces,unsigned l) {
    // The plans contain only integers and are reused across all events.
    thread_local std::map<std::array<unsigned,3>,contraction> plans;
    return plans.try_emplace({n,traces,l},n,traces,l).first->second;
}

// In the continued numerator k.k = (k.k - m0^2) + m0^2 exactly.
// Divide before tensor reduction. This avoids obtaining a trace by
// subtracting several large, nearly equal rank-six or seven terms.
// The pinched triangle has origin q1. Its loop variable is l=k+q1.
// This step would be incorrect for a four-dimensional projected k.
template<class Table>
ct_value contract(Table lookup,const std::vector<long double>& inv,
                  const std::vector<long double>& masses,unsigned rank,bool dual,
                  unsigned traces,unsigned linear,const std::vector<long double>& products,
                  ct_value::number* ir2=nullptr) {
    using R=long double;
    using vec=std::vector<R>;
    const unsigned n=masses.size();
    const auto& plan=projector(n,traces,linear);
    if (n!=4 || !traces || dual)
        return plan.apply(lookup(inv,masses,rank),dual,inv,products,ir2);
    if (products.size()!=linear*(linear+5)/2 || inv.size()!=6)
        throw std::invalid_argument("Malformed traced box");
    auto sum=projector(4,0,linear).apply(lookup(inv,masses,std::max(2u,rank-2)),false,inv,products,ir2);
    const vec tri{inv[1],inv[2],inv[5]},m(masses.begin()+1,masses.end());
    const auto& lower=lookup(tri,m,std::max(2u,rank-2));
    // Index 0 denotes q1, other indices are the linear insertions U_i.
    R gram[8][8]{},relative[8][2]{};
    gram[0][0]=inv[0];
    relative[0][0]=(inv[4]-inv[0]-inv[1])/2;
    relative[0][1]=(inv[3]-inv[0]-inv[5])/2;
    unsigned pos=0;
    for (unsigned i=1;i<=linear;++i) {
        gram[0][i]=gram[i][0]=products[pos++];
        for (int j:{0,1}) relative[i][j]=products[pos++]-gram[i][0];
        for (unsigned j=1;j<i;++j) gram[i][j]=gram[j][i]=products[pos++];
    }
    // k^2 = l^2 - 2 l.q1 + q1^2. Each other linear factor
    // contributes either l.U or -q1.U.
    std::vector<unsigned> slots;
    auto expand=[&](auto& self,unsigned i,unsigned r,unsigned a,R w)->void {
        if (w==0) return;
        if (i<=linear) {
            self(self,i+1,r,a,-w*gram[i][0]);
            slots.push_back(i);
            self(self,i+1,r,a,w);
            slots.pop_back();
        } else if (r) {
            self(self,i,r-1,a+1,w);
            self(self,i,r-1,a,w*gram[0][0]);
            slots.push_back(0);
            self(self,i,r-1,a,-2*w);
            slots.pop_back();
        } else {
            vec values;
            for (unsigned j=0;j<slots.size();++j) {
                const auto x=slots[j];
                values.push_back(relative[x][0]);
                values.push_back(relative[x][1]);
                for (unsigned t=0;t<j;++t) values.push_back(gram[x][slots[t]]);
            }
            ct_value::number pole{};
            sum=sum+w*projector(3,a,slots.size()).apply(lower,false,tri,values,ir2?&pole:nullptr);
            if (ir2) *ir2+=w*pole;
        }
    };
    for (unsigned r=0;r<traces;++r) {
        sum=masses[0]*sum;
        if (ir2) *ir2*=masses[0];
        expand(expand,1,r,0,1);
    }
    return sum;
}
} // namespace hepcat::sm_loop::dyad_moments
