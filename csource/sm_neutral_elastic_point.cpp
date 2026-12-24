#include "sm_neutral_elastic_point.hpp"
#include "sm_tensor_event.hpp"
#include "sm_gluon_cut.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
}

neutral_spin neutral_elastic_point::helicity(const std::array<int,4>& spin) const {
    return {born.helicity(spin),loop.helicity(spin),soft.helicity(spin)};
}

neutral_interference neutral_elastic_point::average() const {
    neutral_interference out{};
    for (const auto& [key,b]:born.linear) {
        out.born+=std::norm(b);
        out.interference+=2.L*std::conj(b)*loop.linear.at(key);
        out.ir+=2.L*std::conj(b)*soft.linear.at(key);
    }
    const R spins=born.axes[0].size()*born.axes[1].size();
    return {out.born/spins,out.interference/spins,out.ir/spins};
}

neutral_elastic_point evaluate_neutral_elastic(const model& sm,const std::string& key,
                                              R e,R z,const ew_inputs& in) {
    const auto axes=neutral_elastic_axes(key);
    const auto mass=[&](int i){return key[i]=='Z'?in.mz:in.mh;};
    if (!(e>mass(0)+mass(1) && e>mass(2)+mass(3) && std::isfinite(e) && std::abs(z)<1))
        throw std::invalid_argument("Expected open neutral channels and an interior angle");
    const auto sub=electroweak(sm,in).on_shell();
    const std::map<std::string,ew_term> shifts{
        {"DeltaMZ2",sub.mz2},{"DeltaMh2",sub.mh2},{"DeltaTadpole",sub.tadpole},
        {"DeltaV",sub.vev},{"DeltaZZ",sub.zz},{"DeltaZh",sub.hh}};
    moment_detail::tensor_event ev(sm,in,e*e,z,model_alpha_s(sm));
    neutral_elastic_point point;
    point.born.axes=point.loop.axes=point.soft.axes=axes;
    for(char a:axes[0]) for(char b:axes[1]) for(char c:axes[2]) for(char d:axes[3]) {
        const std::string spin{a,b,c,d};
        auto f=sew_neutral_elastic(sm,key,spin);
        const auto t=ev.evaluate(f.born),v=ev.evaluate(f.loop,shifts);
        point.uv=std::max(point.uv,std::abs(v.uv));
        if (std::abs(v.uv)+std::abs(v.ir)>1.e-9L*(1+std::abs(v.finite)+std::abs(t.finite)))
            throw std::domain_error("Residual pole in neutral massive boson scattering");
        point.born.linear[spin]=t.finite;
        point.loop.linear[spin]=v.finite;
        point.soft.linear[spin]=v.ir;
    }
    return point;
}
} // namespace hepcat::sm_loop
