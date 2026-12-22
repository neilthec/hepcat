#include "sm_elastic_pair.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_tensor_event.hpp"
#include <algorithm>
#include <cmath>

namespace hepcat::sm_loop {
namespace {
using R=long double;
}
elastic_pair_result::spin elastic_pair_result::helicity(std::array<int,4> h) const {
    unsigned i=0;
    for (int x:h) {
        if (x!=1 && x!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        i=2*i+(x>0);
    }
    return amplitudes[i];
}

struct elastic_pair::data {
    const model& sm;
    ew_inputs in;
    R m;
    struct coefficients {
        moment_detail::prepared_tensor born,loop;
        explicit coefficients(const exchange_pair_expression& a)
            :born(a.born),loop(a.loop) {}
    };
    std::vector<coefficients> amplitudes;
    data(const model& sm,const std::string& field,ew_inputs in)
        :sm(sm),in(in) {
        const auto values=symbolic::bindings(sm,in);
        const auto& mass=sm.particle(field).mass;
        m=mass=="0"?0:values.at(mass);
        if (!(m>0))
            throw std::invalid_argument("Expected a positive lepton mass");
        amplitudes.reserve(16);
        for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) for (int l:{-1,1}) {
            amplitudes.emplace_back(sew_elastic_pair(sm,field,{i,j,k,l}));
        }
    }
};
elastic_pair::elastic_pair(const model& sm,const std::string& field,ew_inputs in)
    :p(std::make_shared<data>(sm,field,in)) {}
R elastic_pair::mass() const {return p->m;}

elastic_pair_result elastic_pair::evaluate(R s,R z) const {
    if (!(s>4*p->m*p->m && std::isfinite(s) && std::abs(z)<1 &&
          s!=p->in.mz*p->in.mz && s!=p->in.mh*p->in.mh))
        throw std::invalid_argument("Expected open elastic scattering away from poles and endpoints");
    elastic_pair_result out{};
    moment_detail::tensor_event event(p->sm,p->in,s,z,model_alpha_s(p->sm));
    for (unsigned i=0;i<16;++i) {
        const auto& f=p->amplitudes[i];
        auto& h=out.amplitudes[i];
        const auto b=event.evaluate(f.born);
        if (!(std::abs(b.finite.imag())<1.e-12L*std::max(1.L,std::abs(b.finite))))
            throw std::runtime_error("Unexpected phase in elastic tree");
        h.born=b.finite.real();
        h.loop=event.evaluate(f.loop);
        if (!(std::abs(h.loop.uv)<1.e-10L*std::max(1.L,std::abs(h.born))))
            throw std::runtime_error("Uncanceled elastic UV pole");
        out.born+=h.born*h.born/4;
        out.virt=out.virt+(h.born/2)*h.loop;
    }
    return out;
}
} // namespace hepcat::sm_loop
