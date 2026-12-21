#pragma once
#include "reduce.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <optional>
#include <stdexcept>

namespace hepcat::sm_loop::current_reduction {
// Three inverse denominators, three squared masses, the invariant,
// D and (D-2). Leave D free through integration. Slots 9,10 are the
// external masses m_q,m_p. Slot 11 is (p,q). The last three slots
// distinguish (q,a), (k,a) and (p,a) before taking parameter moments.
using powers=std::array<int,15>;
struct poly {
    std::map<powers,mpq_class> terms;
    poly()=default;
    poly(long x) { if (x) terms[{}]=x; }
    static poly atom(unsigned i,int n=1) {
        powers e{}; e[i]=n;
        poly p; p.terms[e]=1;
        return p;
    }
    void add(const powers& e,const mpq_class& x) {
        if ((terms[e]+=x)==0) terms.erase(e);
    }
    friend poly operator+(poly a,const poly& b) {
        for (auto& [e,x]:b.terms) a.add(e,x);
        return a;
    }
    friend poly operator-(poly a,const poly& b) {
        for (auto& [e,x]:b.terms) a.add(e,-x);
        return a;
    }
    friend poly operator*(const poly& a,const poly& b) {
        poly c;
        for (auto& [e,x]:a.terms) for (auto& [f,y]:b.terms) {
            auto h=e;
            for (unsigned i=0;i<h.size();++i) h[i]+=f[i];
            c.add(h,x*y);
        }
        return c;
    }
    friend poly operator/(poly p,long n) {
        for (auto& [e,x]:p.terms) x/=n;
        return p;
    }
};
const auto k2=poly::atom(0)+poly::atom(3),m0=poly::atom(3),m1=poly::atom(4);
const auto m2=poly::atom(8);
const auto s=poly::atom(5),D=poly::atom(6);
// Remaining integrals are C(p^2,s,q^2), three tadpoles and B_j for j=0,1,2.
// B_j contains x^j, with x on the second line. Slot 13 has no integral.
// Slots 14 through 18 are x, y, x^2, xy, y^2 on the triangle.
// These parameter moments have no inverse kinematic prefactors.
// 19 and 20 are direct metric coefficients C00 and B00(s,v,b).
using basis=std::array<poly,21>;
inline basis reduce(const poly& numerator,bool massive=false) {
    basis out;
    auto mass=[](int i){return i==2?m2:i?m1:m0;};
    auto gap=[&](int i,int j)->poly {
        if (i==j) return 0;
        if (i && j) return s;
        return massive?poly::atom(i+j==1?10:9,2):poly{};
    };
    auto c=[&](int i,int j){return mass(i)+gap(i,j)-mass(j);};
    for (const auto& [e,w]:numerator.terms) {
        powers r=e;
        std::vector<int> den,num;
        for (int i=0;i<3;++i) {
            if (!e[i]) den.push_back(i);
            for (int j=1;j<e[i];++j) num.push_back(i);
            r[i]=0;
        }
        poly p; p.add(r,w);
        auto add=[&](int pos,const poly& factor=1){out[pos]=out[pos]+p*factor;};
        if (den.empty()) continue;
        if (den.size()==3) { add(0); continue; }
        if (num.size()>2) throw std::logic_error("Triangle rank above two after pinching");
        int i=den[0];
        if (den.size()==1) {
            poly v=1;
            for (int l:num) v=v*c(i,l);
            if (num.size()==2) {
                const auto l=num[0],t=num[1];
                v=v+2*(gap(i,l)+gap(i,t)-gap(l,t))*mass(i)*poly::atom(6,-1);
            }
            add(i+1,v);
            continue;
        }
        const auto j=den[1],base=i?10:j==1?4:7;
        if (num.empty()) { add(base); continue; }
        const auto l=num.front();
        const auto h=gap(j,l)-gap(i,j)-gap(i,l),d=c(i,l);
        if (num.size()==1) {
            add(j+1);
            add(base,d);
            add(base+1,h);
        } else {
            if (l!=num[1]) throw std::logic_error("Expected one missing denominator");
            const auto t=gap(i,j),u=mass(j)-mass(i)-t,g=2*gap(i,l);
            add(j+1,c(j,i)+2*d+2*h);
            add(base,d*d+g*mass(i));
            add(base+1,2*d*h+g*u);
            add(base+2,h*h+g*t);
            add(13,g*(mass(i)+u/2+t/3));
        }
    }
    return out;
}

// Factor common monomials before printing the coefficient of each master.
inline Id collect(Algebra& a,const poly& p,const std::array<Id,12>& vars) {
    if (p.terms.empty()) return a.integer(0);
    std::vector<Id> factors;
    powers lo=p.terms.begin()->first,hi=lo;
    for (const auto& [e,w]:p.terms) for (unsigned i=3;i<vars.size();++i) {
        lo[i]=std::min(lo[i],e[i]);
        hi[i]=std::max(hi[i],e[i]);
    }
    for (unsigned i=3;i<vars.size();++i)
        if (lo[i]) factors.push_back(a.pow(vars[i],lo[i]));
    if (p.terms.size()==1) factors.push_back(a.exact(p.terms.begin()->second));
    else {
        // Every recursive call loses one variable.
        unsigned slot=vars.size()-1;
        while (slot>2 && lo[slot]==hi[slot]) --slot;
        if (slot<=2) throw std::logic_error("Unreduced triangle coefficient");
        std::map<int,poly> pieces;
        for (const auto& [e,w]:p.terms) {
            auto reduced=e;
            for (unsigned j=3;j<vars.size();++j) reduced[j]-=lo[j];
            reduced[slot]=0;
            pieces[e[slot]-lo[slot]].add(reduced,w);
        }
        std::vector<Id> sum;
        for (const auto& [power,part]:pieces) {
            auto coefficient=collect(a,part,vars);
            if (power) coefficient=a.mul({coefficient,a.pow(vars[slot],power)});
            sum.push_back(coefficient);
        }
        factors.push_back(a.add(sum));
    }
    return a.mul(factors);
}

inline Id insert(Algebra& a,const basis& coefficients,Id u,Id v,Id b,Id invariant,
                 std::optional<std::array<Id,2>> masses=std::nullopt) {
    const auto zero=a.integer(0),dim=a.atom("D");
    const auto m=masses?masses->at(0):zero,M=masses?masses->at(1):zero;
    const auto q2=a.pow(m,2),p2=a.pow(M,2);
    const auto c=a.mul({a.exact(mpq_class(1,2)),a.add({p2,q2,a.mul({a.integer(-1),invariant})})});
    std::array<Id,12> vars{zero,zero,zero,u,v,invariant,dim,a.add({dim,a.integer(-2)}),b,m,M,c};
    // Combine equal moments and equal masses before building the
    // expression. D/(D-2) = 1+2/(D-2), also before taking any limits.
    std::map<Id,poly> by_master;
    for (unsigned i=0;i<coefficients.size();++i) {
        if (coefficients[i].terms.empty()) continue;
        Id master=a.integer(1);
        if (i==19) master=a.call("LoopC00",{p2,invariant,q2,u,v,b});
        if (i==20) master=a.call("LoopB00",{invariant,v,b});
        if (i>=14 && i<=18) {
            // LoopPairC multiplies the actual chords (-p,-q), so its
            // vector moments have the opposite sign to x and y.
            static constexpr int index[][2]={{1,0},{2,0},{1,1},{1,2},{2,2}};
            const auto& k=index[i-14];
            master=a.call("LoopPairC",{a.integer(k[0]),a.integer(k[1]),p2,invariant,q2,u,v,b});
        }
        if (!i) master=a.call("LoopC0",{p2,invariant,q2,u,v,b});
        if (i>=1 && i<=3) {
            const auto mass=i==1?u:i==2?v:b;
            if (mass==zero) continue;
            master=a.call("LoopTadpole",{mass});
        }
        if (i>=4 && i<=12) master=a.call("LoopB"+std::to_string((i-4)%3),
            {i<7?p2:i<10?q2:invariant,i<10?u:v,i<7?v:b});
        auto& p=by_master[master];
        for (const auto& [index,w]:coefficients[i].terms) {
            auto e=index;
            if (e[12] || e[13] || e[14]) throw std::logic_error("Unprojected vector");
            if ((e[3]>0 && u==zero) || (e[4]>0 && v==zero) || (e[8]>0 && b==zero)) continue;
            if (masses) {
                if ((m==zero && e[9]>0) || (M==zero && e[10]>0)) continue;
                // Collect external powers before comparing monomials.
                for (unsigned j:{3u,4u,8u}) {
                    if (vars[j]==zero) continue;
                    if (vars[j]==q2) { e[9]+=2*e[j]; e[j]=0; }
                    else if (vars[j]==p2) { e[10]+=2*e[j]; e[j]=0; }
                }
            }
            for (unsigned j:{4u,5u,8u,10u}) for (unsigned k=3;k<j;++k)
                if (vars[k]==vars[j]) { e[k]+=e[j]; e[j]=0; break; }
            auto coeff=i==14 || i==15?-w:w;
            while (e[6]>0 && e[7]==-1) {
                --e[6];
                auto t=e; t[7]=0;
                p.add(t,coeff);
                coeff*=2;
            }
            p.add(e,coeff);
        }
    }
    std::vector<Id> sum;
    for (const auto& [master,p]:by_master) {
        if (masses) {
            if (!p.terms.empty()) sum.push_back(a.mul({master,collect(a,p,vars)}));
            continue;
        }
        std::vector<Id> terms;
        for (const auto& [e,w]:p.terms) {
            std::vector<Id> factors{a.exact(w)};
            for (unsigned j=3;j<vars.size();++j)
                if (e[j]) factors.push_back(a.pow(vars[j],e[j]));
            terms.push_back(a.mul(factors));
        }
        if (!terms.empty()) sum.push_back(a.mul({a.add(terms),master}));
    }
    return sum.empty()?zero:a.add(sum);
}
} // namespace hepcat::sm_loop::current_reduction
