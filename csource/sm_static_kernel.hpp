#pragma once
#include "sm_static_spinas.hpp"
#include "sm_symbolic_inputs.hpp"
#include <cmath>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop::static_detail {
using R=long double;
using C=std::complex<R>;
inline void check(bool ok,const char* msg) {
    if (!ok) throw std::invalid_argument(msg);
}

// Use p on the incoming end, q on the outgoing end and a for the vector
// dyad. Keep p != q with p^2=q^2=p.q=m^2 and a.p=a.q. Moving p right
// and q left by X adj(Y)+Y adj(X)=2 X.Y leaves an a term and a scalar
// multiplying a.p. Minus m times this scalar is the Pauli projection.
//
// For the three links k,k-p,k-q shift k=r+t(up+(1-u)q), with measure
// 2t dt du. The angular average of r X r uses r^2/D times the spin
// closure of X. Four r's give the three pairings times r^4/[D(D+2)].
// In the scalar projection the u dependence and r^4 cancel. This leaves
// P(t)+2 r^2 B(D,t)/D. With delta=(1-t)a+t b-m^2 t(1-t), the integrated
// coefficient, before multiplying by m, has numerator
//   t P(t) - H(t) delta'(t) + 2 t dB/dD delta(t),  H'=t B(4,t).
// H(0)=H(1)=0 removes the pole and converts log(delta) to delta'/delta.
// The last term is the rational remnant of the D-dimensional trace.
//
// A vector spin sum closes (q-k) a (p-k)+n^2 a, including the subtraction
// k [...] k/W, W=M_V^2. The resulting coefficients are
//   P=-2m[2(1-t)(2-t) - m^2 t^2(1-t)/W + n^2 t^2/W],
//   B=-m[(D+2)t-4]/W.
// For the two charged spin sums joined by the three-vector product,
//   P=2mt[2t+1 + m^2 t(1-t)^2/W],
//   B=m[D(t^2-2t+2)+4t^2-4t-4]/W.
// Interchange t and 1-t in the second integral *after* this reduction.
// Both then share N=2W(1-t)(2-t)-m^2 t(1-t)+n^2 t(1+t).
struct kernel {
    Algebra& a;
    Id s,w,b; // m^2, M_V^2, n^2 (or the neutral scalar squared mass in w)

    Id J(int i,int j) const {
        return a.call("LoopStatic",{a.integer(i),a.integer(j),s,w,b});
    }
    Id charged(int i,int j) const {
        const auto pair=a.add({J(i,j+1),J(i,j+2)});
        return a.add({a.mul({a.integer(2),pair}),
                      a.mul({a.integer(-1),s,a.pow(w,-1),J(i+1,j+1)}),
                      a.mul({b,a.pow(w,-1),a.add({J(i+1,j),J(i+2,j)})})});
    }
    Id neutral(Id left,Id right) const {
        // The second chiral contraction n[(q-k)a+a(p-k)] gives
        // P=2n[4(1-t)+m^2 t^3/W], B=n[(D+2)t-4]/W.
        // Set n=m after combining the two chiralities.
        const Id vector=a.add({left,right});
        const Id axial=a.add({left,a.mul({a.integer(-1),right})});
        const auto odd=a.add({a.mul({a.integer(3),J(1,1)}),J(1,2),
                              a.mul({a.integer(2),s,a.pow(w,-1),J(3,0)})});
        return a.add({a.mul({a.pow(vector,2),J(2,1)}),
                      a.mul({a.integer(-1),a.pow(axial,2),odd})});
    }
    Id scalar(Id yukawa) const {
        // Two scalar ends flip the chirality twice. The surviving
        // product has P=2mt(2-t) and B=0 for n=m.
        return a.mul({a.integer(2),a.pow(yukawa,2),a.add({J(2,0),J(2,1)})});
    }
};

struct evaluator {
    const Algebra& a;
    const validation::parameters& parameters;
    std::map<Id,C> cache;
    C get(Id id) {
        if (auto it=cache.find(id);it!=cache.end()) return it->second;
        const auto& n=a.node(id);
        C value{};
        if (n.head=="LoopStatic") {
            check(n.args.size()==5,"Malformed static moment");
            auto scalar=[&](int i) {
                const auto x=get(n.args[i]);
                check(x.imag()==0,"Complex static moment input");
                return x.real();
            };
            auto power=[&](int i) {
                const R p=scalar(i);
                check(p>=0 && p<=3 && p==std::floor(p),"Invalid static power");
                return unsigned(p);
            };
            value=static_moment_integral(power(0),power(1),scalar(2),scalar(3),scalar(4));
        } else if (n.head=="Plus") {
            for (Id k:n.args) value+=get(k);
        } else if (n.head=="Times") {
            value=1;
            for (Id k:n.args) value*=get(k);
        } else value=validation::evaluate_scalar(a,id,parameters);
        check(std::isfinite(std::abs(value)),"Nonfinite static moment");
        cache.emplace(id,value);
        return value;
    }
};

inline static_current project(const model& sm,const std::string& field,const std::string& end,
                              const amp_expression& f1,const amp_expression& f2) {
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    const auto& p=sm.particle(field);
    auto q=d.coupling(p,p,end).first;
    if (sm.particle(end).color==8) {
        auto slot=[&](int i){return a.call("ColorIndex",{a.integer(i)});};
        q=a.mul({q,a.call("ColorGenerator",{slot(2),slot(1),slot(3)})});
    }
    const auto m=d.mass(field);
    auto u=[&](int leg,int end,int index) {
        return a.call("LoopWave",{a.integer(leg),a.integer(1+end),a.integer(1+index)});
    };
    auto matrix=[&](const char* name,bool bar,int i,int j) {
        // adj(X) interchanges the diagonal and negates the off-diagonal.
        const int row=bar?1-j:i,col=bar?1-i:j;
        const auto x=a.call(name,{a.integer(3),a.integer(1+row),a.integer(1+col)});
        return bar && i!=j?a.mul({a.integer(-1),x}):x;
    };
    std::vector<Id> vector,magnetic;
    // With P R=mL and L' P'=m R', the two-component Gordon identity
    // turns 2m V(a) - 2 (p,a) S into k adj(a) and adj(k) a.
    for (int b:{0,1}) for (int i:{0,1}) for (int j:{0,1}) {
        vector.push_back(a.mul({u(2,b,i),matrix("LoopPolarization",b,i,j),u(1,1-b,j)}));
        for (int k:{0,1}) magnetic.push_back(a.mul({u(2,b,i),matrix("LoopP",b,i,k),
                        matrix("LoopPolarization",!b,k,j),u(1,b,j)}));
    }
    const auto current=validation_detail::import_expression(a,f1);
    const auto moment=validation_detail::import_expression(a,f2);
    const std::vector<std::string> masses{p.mass,p.mass,"0"};
    return {{a,a.mul({q,a.add(vector)}),masses},
            {a,a.mul({q,a.add({a.mul({current,a.add(vector)}),
                      a.mul({a.exact(mpq_class(1,2)),a.pow(m,-1),moment,a.add(magnetic)})})}),masses}};
}

} // namespace hepcat::sm_loop::static_detail
