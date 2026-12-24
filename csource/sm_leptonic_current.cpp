#include "sm_leptonic_current.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_tensor_event.hpp"
#include <algorithm>
#include <cmath>

namespace hepcat::sm_loop {
namespace {
using R=long double;
}

leptonic_current_result::spin leptonic_current_result::helicity(std::array<int,4> h) const {
    unsigned i=0;
    for (int x:h) {
        if (x!=1 && x!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        i=2*i+(x>0);
    }
    return amplitudes[i];
}

struct leptonic_current::data {
    const model& sm;
    ew_inputs in;
    R m1,m2;
    struct coefficients {
        moment_detail::prepared_tensor born,loop;
        explicit coefficients(const leptonic_current_expression& a)
            :born(a.born),loop(a.loop) {}
    };
    std::map<unsigned,coefficients> amplitudes;
    data(const model& sm,const std::string& initial,const std::string& final,ew_inputs in)
        :sm(sm),in(in) {
        const auto values=symbolic::bindings(sm,in);
        auto read=[&](const std::string& name) {
            const auto& mass=sm.particle(name).mass;
            if (mass=="0" || !(values.at(mass)>0))
                throw std::invalid_argument("Expected positive charged lepton masses");
            return values.at(mass);
        };
        m1=read(initial);
        m2=read(final);
        const int sign=initial==sm.particle(initial).antiname?1:-1;
        for (int i:{-1,1}) for (int j:{-1,1}) {
            const std::array<int,4> h{sign,i,sign,j};
            amplitudes.emplace(10*(sign>0)+4*(i>0)+(j>0),sew_leptonic_current(sm,initial,final,h));
        }
    }
};

leptonic_current::leptonic_current(const model& sm,const std::string& i,const std::string& j,ew_inputs in)
    :p(std::make_shared<data>(sm,i,j,in)) {}
R leptonic_current::initial_mass() const {return p->m1;}
R leptonic_current::final_mass() const {return p->m2;}

leptonic_current_result leptonic_current::evaluate(R s,R cosine) const {
    if (!(s>p->m1*p->m1 && s>p->m2*p->m2 && std::isfinite(s) &&
          s!=p->in.mw*p->in.mw && std::abs(cosine)<1))
        throw std::invalid_argument("Expected open charged currents away from the W pole and interior angle");
    leptonic_current_result out{};
    moment_detail::tensor_event event(p->sm,p->in,s,cosine,model_alpha_s(p->sm));
    for (const auto& [key,amplitude]:p->amplitudes) {
        auto& h=out.amplitudes[key];
        const auto b=event.evaluate(amplitude.born);
        if (!(std::abs(b.finite.imag())<1.e-12L*std::max(1.L,std::abs(b.finite))))
            throw std::runtime_error("Unexpected phase in leptonic current Born amplitude");
        h.born=b.finite.real();
        h.loop=event.evaluate(amplitude.loop);
        if (!(std::abs(h.loop.uv)<1.e-10L*std::max(1.L,std::abs(h.born))))
            throw std::runtime_error("Uncanceled UV pole in leptonic charged current");
        out.born+=h.born*h.born/2;
        out.virt=out.virt+h.born*h.loop;
    }
    return out;
}
} // namespace hepcat::sm_loop
