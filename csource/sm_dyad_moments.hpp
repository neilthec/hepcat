#pragma once
#include "sm_pair_integrals.hpp"
#include <algorithm>
#include <array>
#include <map>
#include <tuple>
#include <stdexcept>

namespace hepcat::sm_loop::dyad_moments {

// Index zero is the integration momentum. Every other index denotes
// an external two by two spinor product. The pairing is tr(X adj(Y))/2.
// Collect all identities with integer coefficients before introducing
// masses or evaluating any integral.
using label=unsigned char;
using factor=std::pair<label,label>;
using word=std::vector<factor>;
using pencil=std::map<label,int>;
inline pencil operator*(int a,pencil p) {
    for (auto& it:p) it.second*=a;
    return p;
}
inline pencil operator+(pencil p,const pencil& q) {
    for (auto [x,n]:q) if (!(p[x]+=n)) p.erase(x);
    return p;
}
inline pencil operator-(pencil p,const pencil& q) {return p+(-1)*q;}
inline pencil basis(label x){return {{x,1}};}

struct polynomial {
    std::map<word,long long> monomials;
    void add(word w,long long n) {
        if (!n) return;
        std::sort(w.begin(),w.end());
        if (!(monomials[w]+=n)) monomials.erase(w);
    }
    polynomial times(const pencil& x,const pencil& y) const {
        polynomial result;
        for (const auto& [w,n]:monomials) for (auto [i,a]:x) for (auto [j,b]:y) {
            auto more=w;
            more.push_back(std::minmax(i,j));
            result.add(std::move(more),n*a*b);
        }
        return result;
    }
};

// A symmetric integrated tensor is specified by the number of dual
// pairs and the number of each chord. The factors of D distinguish
// closed internal spin sums from the four-dimensional external states.
struct term {
    pair_indices index{};
    unsigned dimension{};
    word external;
    bool operator<(const term& t) const {
        return std::tie(index,dimension,external)<std::tie(t.index,t.dimension,t.external);
    }
};
using expansion=std::map<term,long long>;
inline unsigned rank(pair_indices a){return 2*a[0]+a[1]+a[2]+a[3];}
struct integrate {
    std::vector<pencil> chords;
    std::map<std::vector<label>,expansion> cache;

    static void emit(expansion& out,term t,long long weight) {
        if (!weight) return;
        std::sort(t.external.begin(),t.external.end());
        if (!(out[t]+=weight)) out.erase(t);
    }
    void chord_product(expansion& out,const term& a,long long w,unsigned i,unsigned j) const {
        for (auto [x,n]:chords[i]) for (auto [y,m]:chords[j]) {
            auto t=a;
            ++t.index[i+1]; ++t.index[j+1];
            t.external.push_back(std::minmax(x,y));
            emit(out,std::move(t),w*n*m);
        }
    }

    // The leading zero in a sorted list represents k.k. Trace two
    // slots directly. They either give D, meet one of the remaining
    // metric or momentum factors, or end on two chords.
    const expansion& project(std::vector<label> slots) {
        auto [it,fresh]=cache.try_emplace(slots);
        auto& out=it->second;
        if (!fresh) return out;
        if (slots.empty()) {out[{}]=1;return out;}
        const label first=slots.front();
        slots.erase(slots.begin());
        const auto& lower=project(slots);
        if (!first) {
            for (const auto& [a,w]:lower) {
                auto t=a;
                ++t.index[0];
                emit(out,t,2*(rank(a.index)-a.index[0])*w);
                ++t.dimension;
                emit(out,t,w);
                for (unsigned i=0;i<chords.size();++i)
                    for (unsigned j=0;j<=i;++j) chord_product(out,a,(i==j?1:2)*w,i,j);
            }
            return out;
        }
        for (const auto& [a,w]:lower) for (unsigned i=0;i<chords.size();++i) {
            for (auto [x,c]:chords[i]) {
                auto t=a;
                ++t.index[i+1];
                t.external.push_back(std::minmax(first,x));
                emit(out,std::move(t),w*c);
            }
        }
        for (unsigned i=0;i<slots.size();++i) {
            auto next=slots;
            next.erase(next.begin()+i);
            for (const auto& [a,w]:project(next)) {
                auto t=a;
                ++t.index[0];
                t.external.emplace_back(first,slots[i]);
                emit(out,std::move(t),w);
            }
        }
        return out;
    }
    void add(expansion& out,const polynomial& p,unsigned trace_count) {
        for (const auto& [word,n]:p.monomials) {
            std::vector<label> slots;
            for (auto [x,y]:word) if (!x) slots.push_back(y);
            for (const auto& [a,w]:project(slots)) {
                auto t=a;
                t.dimension+=trace_count;
                for (auto xy:word) if (xy.first) t.external.push_back(xy);
                emit(out,std::move(t),n*w);
            }
        }
    }
};
} // namespace hepcat::sm_loop::dyad_moments
