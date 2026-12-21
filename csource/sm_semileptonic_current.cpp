#include "sm_semileptonic_current.hpp"
#include "sm_semileptonic_inputs.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_symbolic_inputs.hpp"
#include <algorithm>
#include <cmath>

namespace hepcat::sm_loop {
namespace {
using R=long double;
unsigned index(std::array<int,4> h) {
    unsigned i=0;
    for (int x:h) {
        if (x!=1 && x!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        i=2*i+(x>0);
    }
    return i;
}
}
semileptonic_current_result::spin semileptonic_current_result::helicity(std::array<int,4> h) const {
    return amplitudes[index(h)];
}

struct semileptonic_current::data {
    const model& sm;
    ew_inputs in;
    R alpha_s,lepton,up,down;
    std::map<unsigned,semileptonic_current_expression> amplitudes;
    data(const model& sm,const std::string& beam,const std::string& field,ew_inputs in,R alpha_s)
        :sm(sm),in(in),alpha_s(alpha_s) {
        const auto values=symbolic::bindings(sm,in,alpha_s);
        auto read=[&](const model_particle& particle) {
            if (particle.mass=="0" || !(values.at(particle.mass)>0))
                throw std::invalid_argument("Expected massive charged fermions");
            return values.at(particle.mass);
        };
        const auto& p=sm.particle(beam);
        const auto& q=sm.particle(field);
        lepton=read(p);
        up=read(q);
        down=read(pair_detail::charged::down_partner(sm,q));
        for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) {
            const std::array<int,4> h{beam==p.name?-1:1,i,j,k};
            amplitudes.emplace(index(h),sew_semileptonic_current(sm,beam,field,h));
        }
    }
};

semileptonic_current::semileptonic_current(const model& sm,const std::string& beam,
                                         const std::string& up,ew_inputs in)
    :semileptonic_current(sm,beam,up,in,model_alpha_s(sm)) {}
semileptonic_current::semileptonic_current(const model& sm,const std::string& beam,
                                         const std::string& up,ew_inputs in,R alpha_s)
    :p(std::make_shared<data>(sm,beam,up,in,alpha_s)) {}
R semileptonic_current::lepton_mass() const {return p->lepton;}
R semileptonic_current::up_mass() const {return p->up;}
R semileptonic_current::down_mass() const {return p->down;}

semileptonic_current_result semileptonic_current::evaluate(R s,R cosine) const {
    const R threshold=p->up+p->down;
    if (!(s>p->lepton*p->lepton && s>threshold*threshold && std::isfinite(s) &&
          s!=p->in.mw*p->in.mw && std::abs(cosine)<1))
        throw std::invalid_argument("Expected an open doublet away from the W pole and interior angle");
    semileptonic_current_result out{};
    auto value=[&](const amp_expression& f){
        return evaluate_pair_nlo_expression(f,p->sm,p->in,s,cosine,p->alpha_s);
    };
    for (const auto& [key,a]:p->amplitudes) {
        auto& h=out.amplitudes[key];
        const auto b=value(a.born);
        if (!(std::abs(b.finite.imag())<1.e-12L*std::max(1.L,std::abs(b.finite))))
            throw std::runtime_error("Unexpected phase in charged-current tree");
        h.born=b.finite.real();
        h.ew=value(a.ew);
        h.qcd=value(a.qcd);
        if (!(std::max(std::abs(h.ew.uv),std::abs(h.qcd.uv))<
              1.e-10L*std::max(1.L,std::abs(h.born))))
            throw std::runtime_error("Uncanceled UV pole in semileptonic current");
        // Three final colors, one physical neutrino spin, two charged spins.
        out.born+=3*h.born*h.born/2;
        out.ew=out.ew+(3*h.born)*h.ew;
        out.qcd=out.qcd+(3*h.born)*h.qcd;
    }
    return out;
}
} // namespace hepcat::sm_loop
