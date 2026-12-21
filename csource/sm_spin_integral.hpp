#pragma once
#include "loop_integral.hpp"
#include "sm_moment_evaluator.hpp"
#include <algorithm>

namespace hepcat::sm_loop::moment_detail {

// Project the symbolic numerator after scalar substitution. Expand only
// one cycle at a time. The index carried by a monomial is
// (L00,L01,L10,L11,t,epsilon), where t^2 is minus the extra length squared.
class spin_projection {
    using polynomial=loop_sewing::integral::polynomial;
    using counts=std::array<unsigned,4>;
    evaluate& reader;
    std::map<Id,polynomial> polys;
    std::map<std::pair<counts,counts>,term> integrals;
    std::vector<std::array<C,4>> shifts;
    std::vector<R> args;
    bool triangle=false;

    const polynomial& read(Id id) {
        if (auto it=polys.find(id);it!=polys.end()) return it->second;
        const auto& n=reader.a.node(id);
        const auto& h=n.head;
        polynomial p;
        if (!n.compound && h.size()==10 && h.compare(0,9,"LoopEntry")==0) {
            check(h[9]>='0' && h[9]<='5',"Unknown spin integration variable");
            p=polynomial::variable(h[9]-'0');
        } else if (h=="Plus") {
            for (auto k:n.args) p+=read(k);
        } else if (h=="Times") {
            p=polynomial(1.L);
            for (auto k:n.args) {
                const auto& q=read(k);
                if (q.terms.empty()) {p={};break;}
                if (q.terms.size()==1 && q.terms.begin()->first==loop_sewing::integral::powers{})
                    p*=q.terms.begin()->second;
                else p=p*q;
            }
        } else if (h=="Power" && n.args.size()==2 && positive_power(n.args[1])) {
            p=polynomial(1.L);
            const auto& base=read(n.args[0]);
            const auto exponent=unsigned(reader.scalar(n.args[1]));
            for (unsigned j=0;j<exponent;++j) p=p*base;
        } else {
            const auto v=reader.get(id);
            check(!v.loop && v.eps==C{},"Unexpected loop coefficient inside spin numerator");
            p=polynomial(v.finite);
        }
        return polys.emplace(id,std::move(p)).first->second;
    }

    bool positive_power(Id id) {
        const auto n=reader.scalar(id);
        return n>=1 && n<=8 && n==std::floor(n);
    }

    // At each step the first free loop entry either meets a chord
    // or contracts with a complementary entry of the determinant.
    term contract(counts powers,counts index) {
        const auto key=std::make_pair(powers,index);
        if (auto it=integrals.find(key);it!=integrals.end()) return it->second;
        unsigned j=0;
        while (j<4 && !powers[j]) ++j;
        term result{};
        if (j==4) {
            std::vector<R> a(2*index[0],-1);
            for (unsigned i=1;i<=shifts.size();++i) a.insert(a.end(),index[i],i);
            check(a.size()<=8,"Spin integral exceeds rank eight");
            if (a.size()<2) a.resize(2,0);
            a.insert(a.end(),args.begin(),args.end());
            result=reader.tensor(shifts.size()==1?"LoopPairB":shifts.size()==2?"LoopPairC":"LoopPairD",a);
            if (triangle && index[0]) result=multiply(result,{1.L,0,0,-1.L});
        } else {
            --powers[j];
            for (unsigned i=0;i<shifts.size();++i) {
                if (shifts[i][j]==C{}) continue;
                auto ix=index;
                ++ix[i+1];
                result=sum(result,multiply({shifts[i][j]},contract(powers,ix)));
            }
            if (unsigned n=powers[3-j]) {
                --powers[3-j];
                ++index[0];
                result=sum(result,multiply({(j==0 || j==3?2.L:-2.L)*n},contract(powers,index)));
            }
        }
        return integrals.emplace(key,result).first->second;
    }
public:
    explicit spin_projection(evaluate& r):reader(r) {}
    term operator()(const std::vector<Id>& x) {
        check(x.size()>=3 && bool(reader.tensor),"Missing spin integral data");
        const auto degree=reader.scalar(x[0]),mode=reader.scalar(x[1]);
        check(degree>=2 && degree<=4 && degree==std::floor(degree) &&
              (mode==0 || (mode==1 && degree==3) || (mode==2 && degree==4)),
              "Invalid spin integral");
        triangle=mode==1;
        const unsigned n=unsigned(degree);
        unsigned at=mode==2?4:3;
        check(x.size()==at+4*(n-1)+n*(n+1)/2,"Missing spin integral shifts or invariants");
        shifts.resize(n-1);
        for (auto& q:shifts) for (auto& u:q) u=reader.scalar(x[at++]);
        while(at<x.size()) args.push_back(reader.scalar(x[at++]));
        auto p=read(x[2]);
        if (mode==2) {
            // The odd local trace cancels for identical commuting
            // vector insertions. Average only the orthogonal terms.
            for (auto& [k,v]:p.terms) if (k[4]) v*=.5L;
            for (const auto& [k,v]:read(x[3]).terms) if (k[4]) p.terms[k]+=.5L*v;
        }
        term result{};
        for (const auto& [k,v]:p.terms) {
            const unsigned q=k[4]/2;
            if (v==C{} || k[4]%2 || (q && (k[5] || triangle))) continue;
            check(k[0]+k[1]+k[2]+k[3]+k[4]<=8,"Unexpected spin degree");
            R factor=q?2:1;
            for (unsigned i=1;i<q;++i) factor*=-2.L*i;
            const term coeff=q || k[5]?term{0,0,0,factor*v}:term{v};
            result=sum(result,multiply(coeff,contract({k[0],k[1],k[2],k[3]},{q,0,0,0})));
        }
        return result;
    }
};
} // namespace hepcat::sm_loop::moment_detail
