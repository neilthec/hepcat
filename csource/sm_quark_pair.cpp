#include "sm_quark_pair.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_tensor_event.hpp"
#include "sm_semileptonic_inputs.hpp"
#include <algorithm>
#include <cmath>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using spin=std::array<int,4>;
unsigned index(spin h) {
    unsigned i=0;
    for (int x:h) {
        if (x!=1 && x!=-1) throw std::invalid_argument("Expected doubled helicities +1 or -1");
        i=i*2+(x>0);
    }
    return i;
}
quark_pair_rates products(const quark_pair_spin& x,unsigned norm) {
    auto dot=[norm](const auto& a,const auto& b) {
        return (norm*a.singlet)*b.singlet+(norm==9?2:0)*a.octet*b.octet;
    };
    const auto& e=x.electroweak;
    const auto& g=x.strong;
    return {{dot(e,e),2*dot(e,g),dot(g,g)},
            {2*dot(e,x.ew),2*(dot(e,x.mixed)+dot(g,x.ew)),
             2*(dot(e,x.qcd)+dot(g,x.mixed)),2*dot(g,x.qcd)}};
}
} // namespace

quark_pair_spin quark_pair_result::helicity(spin h) const {return amplitudes[index(h)];}
quark_pair_rates quark_pair_result::summed(spin h) const {return products(helicity(h),singlet_norm);}

struct quark_pair::data {
    const model& sm;
    ew_inputs in;
    R alpha_s;
    unsigned norm=9,average=36;
    std::array<R,4> m;
    // Keep the exact coefficient graphs between events. All spin and
    // color components at one angle share a single table of moments.
    using tensor=moment_detail::prepared_tensor;
    std::vector<quark_pair_terms<tensor,tensor>> f;
    data(const model& sm,const std::string& beam,const std::string& field,ew_inputs in,R alpha_s,quark_channel channel)
        :sm(sm),in(in),alpha_s(alpha_s) {
        if (!(alpha_s>=0 && std::isfinite(alpha_s)))
            throw std::invalid_argument("Expected a finite nonnegative strong coupling");
        const auto values=symbolic::bindings(sm,in,alpha_s);
        const auto& b=sm.particle(beam);
        const auto& f2=sm.particle(field);
        auto mass=[&](const auto& q) {return q.mass=="0"?0.L:values.at(q.mass);};
        const auto u=mass(b),v=mass(f2);
        auto second=[&](const std::string& name,R value) {
            if (channel!=quark_channel::charged) return value;
            const auto& q=pair_detail::charged::transition(sm,sm.particle(name)).partner;
            return values.at(q.mass);
        };
        if (channel==quark_channel::weak_transfer) {
            m={u,v,mass(pair_detail::charged::charged_partner(sm,b).partner),
                   mass(pair_detail::charged::charged_partner(sm,f2).partner)};
            norm=b.color*f2.color;
            average=norm*(b.mass=="0"?1:2)*(f2.mass=="0"?1:2);
        } else if (channel==quark_channel::transfer) m={u,v,u,v};
        else m={u,second(beam,u),v,second(field,v)};
        for (auto x:m) if (!((x>0 || (x==0 && channel==quark_channel::weak_transfer)) && std::isfinite(x)))
            throw std::invalid_argument("Invalid external fermion mass");
        f.reserve(16);
        const auto prepare=[](const auto& pair) {
            return quark_color<tensor>{tensor(pair.singlet),tensor(pair.octet)};
        };
        for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) for (int l:{-1,1}) {
            const auto a=sew_quark_pair(sm,beam,field,{i,j,k,l},channel);
            f.push_back({prepare(a.electroweak),prepare(a.strong),prepare(a.ew),
                         prepare(a.mixed),prepare(a.qcd)});
        }
    }
};

quark_pair::quark_pair(const model& sm,const std::string& b,const std::string& f,ew_inputs in,quark_channel channel)
    :quark_pair(sm,b,f,in,model_alpha_s(sm),channel) {}
quark_pair::quark_pair(const model& sm,const std::string& b,const std::string& f,ew_inputs in,R a,quark_channel channel)
    :p(std::make_shared<data>(sm,b,f,in,a,channel)) {}
std::array<R,4> quark_pair::masses() const {return p->m;}
quark_pair_result quark_pair::evaluate(R s,R z) const {return evaluate(s,z,p->in.scale);}

quark_pair_result quark_pair::evaluate(R s,R z,R scale) const {
    const auto& m=p->m;
    auto in=p->in;
    if (!(scale>0 && std::isfinite(scale) && s>std::pow(m[0]+m[1],2) && s>std::pow(m[2]+m[3],2)
          && std::isfinite(s) && std::abs(z)<1 && s!=in.mz*in.mz && s!=in.mh*in.mh))
        throw std::invalid_argument("Expected a positive scale and open quark pairs off singular points");
    in.scale=scale;
    quark_pair_result result{};
    result.singlet_norm=p->norm;
    moment_detail::tensor_event event(p->sm,in,s,z,p->alpha_s);
    auto real=[&](const data::tensor& x) {
        const auto v=event.evaluate(x);
        if (v.finite.imag()!=0 || v.uv!=ct_value::number{} || v.ir!=ct_value::number{})
            throw std::runtime_error("Unexpected Born phase or pole");
        return v.finite.real();
    };
    auto tree=[&](const auto& c){return quark_color<R>{real(c.singlet),real(c.octet)};};
    auto loop=[&](const auto& c){return quark_color<ct_value>{event.evaluate(c.singlet),event.evaluate(c.octet)};};
    for (unsigned i=0;i<p->f.size();++i) {
        const auto& f=p->f[i];
        auto& x=result.amplitudes[i];
        x={tree(f.electroweak),tree(f.strong),loop(f.ew),loop(f.mixed),loop(f.qcd)};
        const auto rates=products(x,p->norm);
        for (unsigned j=0;j<3;++j) result.average.born[j]+=rates.born[j]/p->average;
        for (unsigned j=0;j<4;++j)
            result.average.virt[j]=result.average.virt[j]+(1.L/p->average)*rates.virt[j];
    }
    return result;
}
} // namespace hepcat::sm_loop
