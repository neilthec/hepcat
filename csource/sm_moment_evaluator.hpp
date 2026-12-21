#pragma once
#include "sm_weak_sewing.hpp"
#include "validation_numeric.hpp"
#include <cmath>
#include <functional>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop::moment_detail {
using R=long double;
using C=std::complex<R>;
inline void check(bool ok,const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}
// Evaluate only after assembling a complete symbolic coefficient. The
// Laurent product must retain epsilon times either pole. In particular
// D B_0 contributes a finite -2 at a nonzero scale.
struct term {
    C finite{};
    C uv{},ir{},eps{};
    bool loop=false;
    C ir2{},eps2{};
};
inline term sum(term a,term b) {
    return {a.finite+b.finite,a.uv+b.uv,a.ir+b.ir,a.eps+b.eps,a.loop||b.loop,a.ir2+b.ir2,a.eps2+b.eps2};
}
inline term multiply(term a,term b) {
    check(!a.loop || !b.loop,"Product exceeds one-loop order");
    return {a.finite*b.finite+a.eps*(b.uv+b.ir)+b.eps*(a.uv+a.ir)+a.eps2*b.ir2+b.eps2*a.ir2,
            a.uv*b.finite+b.uv*a.finite,a.ir*b.finite+b.ir*a.finite+a.eps*b.ir2+b.eps*a.ir2,
            a.eps*b.finite+b.eps*a.finite,a.loop||b.loop,
            a.ir2*b.finite+b.ir2*a.finite,a.eps2*b.finite+b.eps2*a.finite+a.eps*b.eps};
}

struct evaluate {
    const Algebra& a;
    const validation::parameters& pars;
    R s,mu2;
    std::map<Id,term> cache;
    std::map<std::array<Id,3>,std::array<ew_function,4>> pairs;

    std::function<term(const std::string&,const std::vector<R>&)> tensor{};

    std::function<term(const std::vector<Id>&)> projection{};

    term get(Id i) {
        const auto it=cache.find(i);
        if (it!=cache.end()) return it->second;
        return cache.emplace(i,visit(i)).first->second;
    }
    R scalar(Id i) {
        const auto t=get(i);
        check(!t.loop && t.eps==C{} && t.eps2==C{} && t.finite.imag()==0,"Expected a real scalar input");
        return t.finite.real();
    }
    term visit(Id i) {
        const auto& n=a.node(i);
        const auto& h=n.head;
        const auto& v=n.args;
        if (h=="LoopSpinIntegral") {
            check(bool(projection),"Spin integrals require a tensor event");
            return projection(v);
        }
        if (h=="LoopS" && !n.compound) return {s};
        if (h=="LoopEpsilon" && !n.compound) return {0,0,0,1};
        if (h=="D" && !n.compound) return {4.L,0,0,-2};
        if (h=="Power" && v.size()==2) {
            // For massive external lines the explicit photon vertex
            // poles are infrared. Tensor moments carry their own poles.
            if (a.node(v.front()).head=="LoopEpsilon") {
                const auto order=scalar(v.back());
                if (order==-2) return {0,0,0,0,true,1};
                if (order==-1) return {0,0,1,0,true};
                if (order==2) return {0,0,0,0,false,0,1};
                throw std::domain_error("Unsupported regulator power");
            }
            const auto base=get(v.front());
            check(!base.loop,"Unexpected power of a loop moment");
            const R n=scalar(v.back());
            if (base.eps==C{} && base.eps2==C{}) return {validation::evaluate_scalar(a,i,pars)};
            // Includes (D-4)^2, whose first nonzero term multiplies 1/eps^2.
            if (n>=0 && n<=64 && n==std::floor(n)) {
                term x{1},b=base;
                for (unsigned k=unsigned(n);k;k>>=1) {
                    if (k&1u) x=multiply(x,b);
                    b=multiply(b,b);
                }
                return x;
            }
            check(base.finite.imag()==0 && base.finite.real()!=0 &&
                (base.finite.real()>0 || n==std::floor(n)),"Invalid dimensional power");
            const R u=std::pow(base.finite.real(),n);
            const C r=base.eps/base.finite;
            return {u,0,0,n*u*r,false,0,n*u*(base.eps2/base.finite+(n-1)*r*r/2.L)};
        }
        if (h=="LoopPairB" || h=="LoopPairC" || h=="LoopPairD" || h=="LoopPairMoment" ||
            h=="LoopPairJ0" || h=="LoopPairJLog" || h=="LoopPairMassLog" || h=="LoopPairLog") {
            check(bool(tensor),"Pair tensor moments need the pair integration library");
            std::vector<R> args;
            for (Id id:v) args.push_back(scalar(id));
            return tensor(h,args);
        }
        if (h=="Plus") {
            term result{};
            for (Id k:v) result=sum(result,get(k));
            return result;
        }
        if (h=="Times") {
            // A massless residue has zero coefficient multiplying the
            // singular derivative of the scaleless pair. Eliminate it first.
            for (Id k:v) if (a.node(k).head=="ModelParameter" || a.node(k).head=="Power")
                if (get(k).finite==C{} && get(k).eps==C{} && get(k).eps2==C{} && !get(k).loop) return {};
            term result{1.L};
            for (Id k:v) result=multiply(result,get(k));
            return result;
        }
        if (h=="LoopRealPart" && v.size()==1) {
            auto x=get(v[0]);
            x.finite=x.finite.real();
            x.uv=x.uv.real(); x.ir=x.ir.real(); x.eps=x.eps.real();
            x.ir2=x.ir2.real(); x.eps2=x.eps2.real();
            return x;
        }
        if (h=="LoopTadpole" && v.size()==1) {
            const R u=scalar(v[0]);
            return {u?u*(1+std::log(mu2/u)):0,u,0,0,true};
        }
        if ((h=="LoopB0" || h=="LoopB1" || h=="LoopB2" || h=="LoopB0Prime" || h=="LoopB1Prime" || h=="LoopB2Prime") && v.size()==3) {
            const unsigned index=h[5]-'0';
            const bool prime=h.size()>6;
            const R x=scalar(v[0]),u=scalar(v[1]),b=scalar(v[2]);
            if (!x && !u && !b) {
                check(!prime,"Undefined scaleless slope");
                const R pole=1.L/(index+1);
                return {0.L,pole,-pole,0,true};
            }
            auto [result,fresh]=pairs.try_emplace(std::array<Id,3>{v[0],v[1],v[2]});
            if (fresh) result->second=sewing_detail::bubble_moments(u,b,x,mu2);
            const auto& p=result->second[index];
            const auto& t=prime?p.slope:p.value;
            return {t.finite,t.uv,t.ir,0,true};
        }
        return {validation::evaluate_scalar(a,i,pars)};
    }
};
} // namespace hepcat::sm_loop::moment_detail
