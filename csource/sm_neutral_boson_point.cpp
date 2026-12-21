#include "sm_neutral_boson_point.hpp"
#include "sm_tensor_event.hpp"
#include "sm_gluon_cut.hpp"
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
long double neutral_point::averaged() const {
    long double sum=0;
    for (const auto& [key,v]:linear) sum+=std::norm(v);
    return sum/(axes[0].size()*axes[1].size());
}

neutral_point evaluate_neutral_bosons(const model& sm,const std::string& key,
                                     long double energy,long double cosine,const ew_inputs& in) {
    neutral_point point;
    const auto axes=point.axes=neutral_axes(key);
    auto mass=[&](char c){return c=='Z'?in.mz:c=='h'?in.mh:0.L;};
    if (!(energy>std::max(mass(key[0])+mass(key[1]),mass(key[2])+mass(key[3])) &&
          std::isfinite(energy) && std::abs(cosine)<1))
        throw std::invalid_argument("Expected an open neutral scattering point");
    moment_detail::tensor_event event(sm,in,energy*energy,cosine,model_alpha_s(sm));
    for (char a:axes[0]) for(char b:axes[1]) for(char c:axes[2]) for(char d:axes[3]) {
        const std::string spin{a,b,c,d};
        auto p=event.evaluate(sew_neutral_bosons(sm,key,spin).amplitude);
        if (std::abs(p.uv)+std::abs(p.ir)>1e-9L*(1+std::abs(p.finite)))
            throw std::domain_error("Uncancelled pole in neutral boson scattering");
        point.linear.emplace(spin,p.finite);
    }
    return point;
}
} // namespace hepcat::sm_loop
