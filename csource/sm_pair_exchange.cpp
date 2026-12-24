#include "sm_pair_exchange.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_tensor_event.hpp"
#include <cmath>

namespace hepcat::sm_loop {
namespace {
using R=long double;
}

exchange_pair_result::spin exchange_pair_result::helicity(std::array<int,4> h) const {
    unsigned i=0;
    for (int x:h) {
        if (x!=1 && x!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        i=2*i+(x>0);
    }
    return amplitudes[i];
}

struct exchange_pair::data {
    const model& sm;
    ew_inputs in;
    R m,n;
    struct coefficients {
        moment_detail::prepared_tensor born,loop;
        explicit coefficients(const exchange_pair_expression& a)
            :born(a.born),loop(a.loop) {}
    };
    std::map<unsigned,coefficients> amplitudes;
    data(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
        :sm(sm),in(in) {
        const auto values=symbolic::bindings(sm,in);
        auto read=[&](const std::string& name) -> R {
            const auto& mass=sm.particle(name).mass;
            if (mass=="0") return 0;
            if (!(values.at(mass)>0))
                throw std::invalid_argument("A positive charged-particle mass is required");
            return values.at(mass);
        };
        n=read(beam);
        m=read(field);
        for (unsigned j=0;j<16;++j) {
            if ((n==0 && j/4!=1) || (m==0 && j%4!=1)) continue;
            const std::array<int,4> h{j&8?1:-1,j&4?1:-1,j&2?1:-1,j&1?1:-1};
            amplitudes.emplace(j,sew_exchange_pair(sm,beam,field,h));
        }
    }
};

exchange_pair::exchange_pair(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
    :p(std::make_shared<data>(sm,beam,field,in)) {}
R exchange_pair::mass() const {return p->m;}
R exchange_pair::beam_mass() const {return p->n;}

exchange_pair_result exchange_pair::evaluate(R s,R cosine) const {
    if (!(s>4*p->m*p->m && s>4*p->n*p->n && std::isfinite(s) && s!=p->in.mz*p->in.mz &&
          s!=p->in.mh*p->in.mh && std::abs(cosine)<1))
        throw std::invalid_argument("Expected open pair away from neutral poles and interior angle");
    exchange_pair_result out{};
    moment_detail::tensor_event event(p->sm,p->in,s,cosine,model_alpha_s(p->sm));
    for (const auto& [key,amplitude]:p->amplitudes) {
        auto& h=out.amplitudes[key];
        const auto b=event.evaluate(amplitude.born);
        if (!(std::abs(b.finite.imag())<1.e-12L*std::max(1.L,std::abs(b.finite))))
            throw std::runtime_error("Unexpected phase in exchanged tree amplitude");
        h.born=b.finite.real();
        h.loop=event.evaluate(amplitude.loop);
        if (!(std::abs(h.loop.uv)<1.e-10L*std::max(1.L,std::abs(h.born))))
            throw std::runtime_error("Uncanceled UV pole in exchanged amplitude");
        const R spin_average=p->n==0?1.L:.25L;
        out.born+=spin_average*h.born*h.born;
        out.virt=out.virt+(2*spin_average*h.born)*h.loop;
    }
    return out;
}

struct neutrino_scattering::data {
    const model& sm;
    ew_inputs in;
    moment_detail::prepared_tensor born,loop;
    data(const model& sm,ew_inputs in,const exchange_pair_expression& x)
        :sm(sm),in(in),born(x.born),loop(x.loop) {}
};

neutrino_scattering::neutrino_scattering(const model& sm,const std::string& beam,
                                         const std::string& field,bool like,ew_inputs in)
    :p(std::make_shared<data>(sm,in,sew_neutrino_scattering(sm,beam,field,like))) {}

exchange_pair_result::spin neutrino_scattering::evaluate(R s,R cosine) const {
    if (!(s>0 && std::isfinite(s) && std::abs(cosine)<1))
        throw std::invalid_argument("Expected positive s and an interior angle");
    moment_detail::tensor_event event(p->sm,p->in,s,cosine,model_alpha_s(p->sm));
    const auto b=event.evaluate(p->born),v=event.evaluate(p->loop);
    if (!(std::abs(b.finite.imag())<1.e-12L && std::abs(v.uv)+std::abs(v.ir)<1.e-10L &&
          std::isfinite(std::abs(b.finite)+std::abs(v.finite))))
        throw std::runtime_error("Invalid neutrino scattering or uncanceled pole");
    return {b.finite.real(),v};
}
} // namespace hepcat::sm_loop
