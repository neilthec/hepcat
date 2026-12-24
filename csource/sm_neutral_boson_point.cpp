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

namespace {
using R=long double;
using Projection=moment_detail::prepared_tensor;
template<class ProjectionAt>
neutral_point evaluate_point(const model& sm,const std::string& key,R energy,R cosine,
                             const ew_inputs& in,ProjectionAt projection) {
    neutral_point point;
    const auto axes=point.axes=neutral_axes(key);
    auto mass=[&](char c){return c=='Z'?in.mz:c=='h'?in.mh:0.L;};
    if (!(energy>std::max(mass(key[0])+mass(key[1]),mass(key[2])+mass(key[3])) &&
          std::isfinite(energy) && std::abs(cosine)<1))
        throw std::invalid_argument("Expected an open neutral scattering point");
    moment_detail::tensor_event event(sm,in,energy*energy,cosine,model_alpha_s(sm));
    for (char a:axes[0]) for(char b:axes[1]) for(char c:axes[2]) for(char d:axes[3]) {
        const std::string spin{a,b,c,d};
        const auto p=event.evaluate(projection(spin));
        if (!(std::isfinite(std::abs(p.finite)) &&
              std::abs(p.uv)+std::abs(p.ir)<=1e-9L*(1+std::abs(p.finite))))
            throw std::domain_error("Uncancelled pole in neutral boson scattering");
        point.linear.emplace(spin,p.finite);
    }
    return point;
}
} // namespace

struct neutral_boson_kernel::state {
    const model& sm;
    std::string key;
    ew_inputs in;
    std::map<std::string,Projection> terms;
    state(const model& sm,const std::string& key,const ew_inputs& in):sm(sm),key(key),in(in) {
        const auto ax=neutral_axes(key);
        for (char a:ax[0]) for (char b:ax[1]) for (char c:ax[2]) for (char d:ax[3]) {
            const std::string spin{a,b,c,d};
            terms.try_emplace(spin,sew_neutral_bosons(sm,key,spin).amplitude);
        }
    }
};

neutral_boson_kernel::neutral_boson_kernel(const model& sm,const std::string& key,const ew_inputs& in)
    :p(std::make_shared<state>(sm,key,in)) {}

neutral_point neutral_boson_kernel::evaluate(R energy,R cosine) const {
    return evaluate_point(p->sm,p->key,energy,cosine,p->in,
        [&](const std::string& spin)->const Projection& {return p->terms.at(spin);});
}

neutral_point evaluate_neutral_bosons(const model& sm,const std::string& key,
                                     R energy,R cosine,const ew_inputs& in) {
    // Keep the single-point call streaming, with one projection resident.
    return evaluate_point(sm,key,energy,cosine,in,[&](const std::string& spin) {
        return Projection(sew_neutral_bosons(sm,key,spin).amplitude);
    });
}
} // namespace hepcat::sm_loop
