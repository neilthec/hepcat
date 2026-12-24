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

namespace {
using Shifts=std::map<std::string,ew_term>;
struct Projection {
    moment_detail::prepared_tensor born,loop;
    explicit Projection(const neutral_elastic_formula& f):born(f.born),loop(f.loop) {}
};

Shifts local_shifts(const model& sm,const ew_inputs& in) {
    const auto sub=electroweak(sm,in).on_shell();
    return {{"DeltaMZ2",sub.mz2},{"DeltaMh2",sub.mh2},{"DeltaTadpole",sub.tadpole},
            {"DeltaV",sub.vev},{"DeltaZZ",sub.zz},{"DeltaZh",sub.hh}};
}
template<class ProjectionAt>
neutral_elastic_point evaluate_point(const model& sm,const std::string& key,
                                     R e,R z,const ew_inputs& in,const Shifts& shifts,
                                     ProjectionAt projection) {
    const auto axes=neutral_elastic_axes(key);
    const auto mass=[&](int i){return key[i]=='Z'?in.mz:in.mh;};
    if (!(e>mass(0)+mass(1) && e>mass(2)+mass(3) && std::isfinite(e) && std::abs(z)<1))
        throw std::invalid_argument("Expected open neutral channels and an interior angle");
    moment_detail::tensor_event ev(sm,in,e*e,z,model_alpha_s(sm));
    neutral_elastic_point point;
    point.born.axes=point.loop.axes=point.soft.axes=axes;
    for(char a:axes[0]) for(char b:axes[1]) for(char c:axes[2]) for(char d:axes[3]) {
        const std::string spin{a,b,c,d};
        const auto& f=projection(spin);
        const auto t=ev.evaluate(f.born),v=ev.evaluate(f.loop,shifts);
        point.uv=std::max(point.uv,std::abs(v.uv));
        if (!(std::isfinite(std::abs(v.finite)+std::abs(t.finite)) &&
              std::abs(v.uv)+std::abs(v.ir)<=
                  1.e-9L*(1+std::abs(v.finite)+std::abs(t.finite))))
            throw std::domain_error("Residual pole in neutral massive boson scattering");
        point.born.linear[spin]=t.finite;
        point.loop.linear[spin]=v.finite;
        point.soft.linear[spin]=v.ir;
    }
    return point;
}
} // namespace

struct neutral_elastic_kernel::state {
    const model& sm;
    std::string key;
    ew_inputs in;
    Shifts shifts;
    std::map<std::string,Projection> terms;
    state(const model& sm,const std::string& key,const ew_inputs& in)
        :sm(sm),key(key),in(in),shifts(local_shifts(sm,in)) {
        const auto ax=neutral_elastic_axes(key);
        for (char a:ax[0]) for (char b:ax[1]) for (char c:ax[2]) for (char d:ax[3]) {
            const std::string spin{a,b,c,d};
            terms.try_emplace(spin,sew_neutral_elastic(sm,key,spin));
        }
    }
};

neutral_elastic_kernel::neutral_elastic_kernel(const model& sm,const std::string& key,const ew_inputs& in)
    :p(std::make_shared<state>(sm,key,in)) {}

neutral_elastic_point neutral_elastic_kernel::evaluate(R e,R z) const {
    return evaluate_point(p->sm,p->key,e,z,p->in,p->shifts,
        [&](const std::string& spin)->const Projection& {return p->terms.at(spin);});
}

neutral_elastic_point evaluate_neutral_elastic(const model& sm,const std::string& key,
                                              R e,R z,const ew_inputs& in) {
    return evaluate_point(sm,key,e,z,in,local_shifts(sm,in),[&](const std::string& spin) {
        return Projection(sew_neutral_elastic(sm,key,spin));
    });
}
} // namespace hepcat::sm_loop
