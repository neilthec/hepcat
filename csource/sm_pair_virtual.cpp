#include "sm_pair_virtual.hpp"
#include "sm_pair_virtual_spin.hpp"
#include "sm_pair_vertex.hpp"
#include "sm_pair_integrals.hpp"
#include "loop_integral.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using correction=pair_virtual_result::spin::correction;
constexpr R pi=3.141592653589793238462643383279502884L;
constexpr R loop=1/(16*pi*pi);

void add(integrated_photon& sum,R weight,const integrated_photon& x) {
    sum.double_pole+=weight*x.double_pole;
    sum.single_pole+=weight*x.single_pole;
    sum.finite+=weight*x.finite;
}

struct vertices {
    R charge2;
    std::array<open_value,5> ends;
    vertices(R coupling,const pair_vertex& v)
        :charge2(coupling*coupling),ends{v.vector,v.axial,v.momentum,v.scalar,v.pseudoscalar} {}
    correction apply(const std::array<R,5>& weights) const {
        correction total;
        for (unsigned i=0;i<5;++i) {
            const auto& x=ends[i];
            const R factor=loop*charge2*weights[i];
            total.double_pole+=factor*x.double_pole;
            total.single_pole+=factor*x.single_pole;
            total.finite+=factor*x.finite;
        }
        return total;
    }
};

struct virtual_pair {
    const two_mass_evaluator& k;
    R mu;
    vertices first,second;
    virtual_pair(const two_mass_evaluator& param,R scale)
        :k(param),mu(scale),
         first(k.beam_charge,evaluate_pair_vertex(k.beam_mass,k.s,mu)),
         second(k.final_charge,evaluate_pair_vertex(k.m,k.s,mu)) {}

    pair_virtual_result at(R cosine) const {
        using namespace pair_detail;
        if (!(std::abs(cosine)<1)) throw std::invalid_argument("Need an interior scattering angle");
        const R a=k.beam_mass*k.beam_mass,b=k.m*k.m;
        virtual_spin<R> kin(k,cosine,{-1,-1,-1,-1});
        struct product { connection link; pair_tensor coeff; };
        std::vector<product> tensors;
        connections([&](connection link){
            // A zero coupling can remove a neutral product altogether.
            if (link.first==exchange::higgs || link.second==exchange::higgs) {
                if (!k.beam_yukawa || !k.final_yukawa) return;
            }
            if (link.first==exchange::weak || link.second==exchange::weak) {
                if ((!k.beam_left && !k.beam_right) || (!k.final_left && !k.final_right)) return;
            }
            tensors.push_back({link,pair_integrals({a,a,b,b,k.s,kin.transfer(link.crossed)},
                {kin.mass2(link.first),a,kin.mass2(link.second),b},mu)});
        });
        pair_virtual_result result{};
        for (unsigned index=0;index<16;++index) {
            std::array<int,4> h;
            for (int i=0;i<4;++i) h[i]=(index&(8>>i))?1:-1;
            const virtual_spin<R> spin(k,cosine,h);
            const auto p=spin.vertices();
            auto& out=result.amplitudes[index];
            out.born=p.tree;
            out.initial=first.apply(p.first);
            out.final=second.apply(p.second);
            auto& joined=out.interference;
            for (const auto& item:tensors) {
                spin.sew(item.link,[&](int i,int j,R coeff) {
                    const auto& t=item.coeff;
                    const auto& x=i<0?t.metric:i==0?t.scalar:j==0?t.vector[i-1]:t.tensor[i-1][j-1];
                    joined.double_pole+=loop*coeff*x.double_pole;
                    joined.single_pole+=loop*coeff*x.ir;
                    joined.finite+=loop*coeff*x.finite;
                });
            }
            result.born+=k.weight*p.tree*p.tree;
            auto include=[&](integrated_photon& part,const correction& x) {
                add(part,2*k.weight*p.tree,{x.double_pole.real(),x.single_pole.real(),x.finite.real()});
            };
            include(result.initial,out.initial);
            include(result.final,out.final);
            include(result.interference,out.interference);
        }
        for (auto x:{result.initial,result.final,result.interference}) add(result.virt,1,x);
        if (!std::isfinite(result.virt.finite)) throw std::runtime_error("Nonfinite photonic correction");
        return result;
    }
};
} // namespace

pair_virtual_result::spin pair_virtual_result::helicity(std::array<int,4> h) const {
    unsigned index=0;
    for (int i:h) {
        if (i!=1 && i!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        index=2*index+(i>0);
    }
    return amplitudes[index];
}
pair_virtual_result evaluate_pair_virtual(const two_mass_evaluator& k,R cos,R mu) {
    pair_detail::require_two_mass(k);
    return virtual_pair(k,mu).at(cos);
}

pair_photonic_rate integrate_photonic_pair(const two_mass_evaluator& k,R mu,unsigned order,R min_pair_mass) {
    pair_detail::require_two_mass(k);
    const auto photon=integrate_pair_radiation(k,mu,order,min_pair_mass);
    const virtual_pair f(k,mu);
    const R a=std::sqrt(1-4*k.beam_mass*k.beam_mass/k.s);
    const R b=std::sqrt(1-4*k.m*k.m/k.s);
    pair_photonic_rate rate{};
    rate.born=photon.born;
    rate.real=photon.real;
    // Flatten the logs of the relative rapidities near either beam.
    const R u=4*k.beam_mass*k.beam_mass/k.s,v=4*k.m*k.m/k.s;
    const R c=a*b,Y=std::asinh(c/std::sqrt(u+v-u*v));
    const auto nodes=loop_sewing::integral::unit_rule(order);
    const unsigned pieces=unsigned(std::ceil(Y/1.5L));
    for (unsigned j=0;j<pieces;++j) for (auto [u0,w0]:nodes) {
        const R t=(j+u0)/pieces,w=w0/pieces;
        const R y=Y*(2*t-1),cosine=std::tanh(y)/c;
        if (!(std::abs(cosine)<1))
            throw std::runtime_error("Insufficient angular precision near a beam");
        const R jac=Y/(c*std::cosh(y)*std::cosh(y));
        add(rate.virt,w*jac*b/(16*pi*k.s*a),f.at(cosine).virt);
    }
    const R net=std::abs(rate.real.single_pole+rate.virt.single_pole)
               +std::abs(rate.real.double_pole+rate.virt.double_pole);
    if (!(net<=1.e-9L*rate.born))
        throw std::runtime_error("Integrated poles did not cancel. Increase quadrature order or precision.");
    rate.inclusive=rate.born+rate.real.finite+rate.virt.finite;
    if (!std::isfinite(rate.inclusive)) throw std::runtime_error("Nonfinite inclusive rate");
    return rate;
}
} // namespace hepcat::sm_loop
