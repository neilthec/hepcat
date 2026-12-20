#pragma once
#include <algorithm>
#include <array>
#include <map>
#include <stdexcept>
#include <vector>

namespace hepcat::sm_loop::real_trace {
// Work in units of sqrt(s). Exponents of m M/s, x=2(p,k)/s, y=2(r,k)/s,
// u=m^2/s and v=M^2/s in the numerator after multiplying by x^2 y^2.
// All pairing coefficients
// are integers once a common factor of 2^6 is extracted.
using power=std::array<unsigned,5>;
using polynomial=std::map<power,long>;
constexpr long scale=64;
enum end { p,r,k,total,a,b };
using word=std::vector<end>;
using products=std::vector<std::pair<end,end>>;

inline void add(polynomial& poly, power h, long c) {
    if (c && !(poly[h]+=c)) poly.erase(h);
}

// Multiply by a dyad contraction. Inputs are on shell and total=p+r+k.
inline void multiply(polynomial& poly, end i, end j) {
    if (i>j) std::swap(i,j);
    std::array<long,6> factor{};
    if (i==p && j==p) factor[4]=2;
    else if (i==r && j==r) factor[5]=2;
    else if (i==p && j==r) factor={1,0,-1,-1,-1,-1};
    else if (i==p && j==k) factor[2]=1;
    else if (i==r && j==k) factor[3]=1;
    else if (i==p && j==total) factor={1,0,0,-1,1,-1};
    else if (i==r && j==total) factor={1,0,-1,0,-1,1};
    else if (i==k && j==total) factor={0,0,1,1};
    else if (i==total && j==total) factor[0]=2;
    else if (i!=k || j!=k) throw std::logic_error("Uncontracted real-emission dyad");
    polynomial out;
    for (auto& [h,c]:poly) {
        if (c%2) throw std::logic_error("Insufficient precision in exact dyad contraction");
        for (unsigned n=0;n<factor.size();++n) if (factor[n]) {
            auto next=h;
            if (n) ++next[n-1];
            add(out,next,factor[n]*(c/2));
        }
    }
    poly.swap(out);
}

// Two insertions of the same polarization. With the transverse minus
// projector a direct self-pair gives -4. Otherwise join the other ends.
// The massive polarization has an additional total-momentum product.
inline long transverse(products& pairs, end polarization) {
    word exposed;
    for (auto it=pairs.begin();it!=pairs.end();) {
        auto [i,j]=*it;
        if (i==polarization && j==polarization) {
            pairs.erase(it);
            return -4;
        }
        if (i==polarization || j==polarization) {
            exposed.push_back(i==polarization ? j : i);
            it=pairs.erase(it);
        } else ++it;
    }
    if (exposed.size()!=2) throw std::logic_error("Incomplete polarization pair");
    pairs.emplace_back(exposed.front(),exposed.back());
    return -1;
}
inline void replace(products& pairs, end from, end to) {
    for (auto& [i,j]:pairs) {
        if (i==from) i=to;
        if (j==from) j=to;
    }
}

enum class projection { born, real, ward };
struct contraction {
    bool scalar;
    projection mode;
    polynomial numerator;

    void accumulate(const products& pairs, power h, long sign) {
        polynomial term{{h,sign*scale}};
        for (auto [i,j]:pairs) multiply(term,i,j);
        for (auto& [key,c]:term) add(numerator,key,c);
    }
    void project(products pairs, power h, long sign) {
        if (mode==projection::ward) replace(pairs,b,k);
        if (mode==projection::real) sign*=transverse(pairs,b);
        if (scalar) return accumulate(pairs,h,sign);
        products parallel=pairs;
        replace(parallel,a,total);
        accumulate(parallel,h,sign);
        sign*=transverse(pairs,a);
        accumulate(pairs,h,sign);
    }
    // The parity-even part follows recursively from
    // X adj(Y) + Y adj(X) = 2(X,Y) 1. Both spinor orientations contribute
    // two to the empty trace. The mixed parity term vanishes after summing
    // source spins because total is a sum of the three final momenta.
    void trace(const word& chain, products& pairs, power h, long coefficient) {
        if (chain.empty()) return project(pairs,h,4*coefficient);
        for (unsigned j=1;j<chain.size();++j) {
            word rest(chain.begin()+1,chain.end());
            rest.erase(rest.begin()+j-1);
            pairs.emplace_back(chain.front(),chain[j]);
            trace(rest,pairs,h,coefficient);
            pairs.pop_back();
            coefficient=-coefficient;
        }
    }
};

// Open the massless vector at either end of J. The four terms are
// [2(p,b)+b k] J / x - J [2(r,b)+k b] / y.
// Each adjacent pair in a word alternates dyad and adjugate.
struct emission {
    long coefficient;
    word chain;
    products pairs;
    unsigned denominator; // x or y
};
inline polynomial sew(bool scalar, bool axial, projection mode) {
    const word current=scalar?word{}:word{a};
    word left=current, right=current;
    left.insert(left.begin(),{b,k});
    right.insert(right.end(),{k,b});
    std::vector<emission> terms={{2,current,{{p,b}},1},{1,left,{},1},
                            {-2,current,{{r,b}},2},{-1,right,{},2}};
    if (mode==projection::born) terms={{1,current,{},0}};
    contraction out{scalar,mode,{}};
    for (const auto& l:terms) for (const auto& h:terms) {
        power degree{};
        if (mode!=projection::born) {
            degree={0,2,2};
            --degree[l.denominator];
            --degree[h.denominator];
        }
        auto pairs=l.pairs;
        pairs.insert(pairs.end(),h.pairs.begin(),h.pairs.end());
        const long coeff=l.coefficient*h.coefficient;
        // Opposite spinor brackets close on momentum. Same brackets
        // close on mass. The two mass insertions switch the relative
        // chirality of the current, reversing their sign for axial ends.
        for (bool mass:{false,true}) {
            word trace;
            if (!mass) trace.push_back(p);
            trace.insert(trace.end(),l.chain.begin(),l.chain.end());
            if (!mass) trace.push_back(r);
            trace.insert(trace.end(),h.chain.rbegin(),h.chain.rend());
            degree[0]=mass;
            out.trace(trace,pairs,degree,mass && !axial ? -coeff : coeff);
        }
    }
    return out.numerator;
}

// Separate the eikonal contribution 4 B D. Here
// D = x y (1-u-v-x-y) - u y^2 - v x^2.
// For each independent mass monomial the residual must be divisible by
// x y and symmetric quadratic in x,y. Match both terms with exact integers.
struct reduction {
    polynomial born, sum_squared, squares;
    reduction(bool scalar, bool axial) {
        if (!sew(scalar,axial,projection::ward).empty())
            throw std::logic_error("Real-emission Ward identity failed");
        auto terms=sew(scalar,axial,projection::real);
        for (auto& [d,c]:sew(scalar,axial,projection::born)) {
            const auto [n,x,y,u,v]=d;
            if (x || y) continue; // k=0 in the two-body weight
            add(born,d,c);
            add(terms,{n,1,1,u,v},-4*c);
            add(terms,{n,2,1,u,v},4*c);
            add(terms,{n,1,2,u,v},4*c);
            add(terms,{n,0,2,u+1,v},4*c);
            add(terms,{n,1,1,u+1,v},4*c);
            add(terms,{n,1,1,u,v+1},4*c);
            add(terms,{n,2,0,u,v+1},4*c);
        }
        while (!terms.empty()) {
            const auto [n,x,y,u,v]=terms.begin()->first;
            if (x==0 || y==0 || x+y!=4)
                throw std::logic_error("Unresolved real-emission terms");
            const auto mixed=terms[{n,2,2,u,v}];
            const auto pure=terms[{n,1,3,u,v}];
            if (mixed%2 || terms[{n,3,1,u,v}]!=pure)
                throw std::logic_error("Asymmetric radiation coefficients");
            add(sum_squared,{n,0,0,u,v},mixed/2);
            add(squares,{n,0,0,u,v},pure-mixed/2);
            terms.erase({n,2,2,u,v});
            terms.erase({n,1,3,u,v});
            terms.erase({n,3,1,u,v});
        }
    }
};
} // namespace hepcat::sm_loop::real_trace
