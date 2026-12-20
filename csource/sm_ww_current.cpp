#include "sm_ww_current_kernel.hpp"
#include "sm_pair_integrals.hpp"

namespace hepcat::sm_loop {
namespace {
using R=long double;
using V=ct_value;
using namespace ww_detail;

// All 36 spin choices use the same tensor integrals. Cache the
// coefficients, not the spin amplitudes, for the life of one event.
struct tensors {
    R scale;
    std::map<std::pair<std::vector<R>,std::vector<R>>,pair_tensor> cache;
    V operator()(const routing<R>& route,int mask,int i,int j) {
        const auto& t=*route.integral(mask,[&](std::vector<R> s,std::vector<R> m){
            auto [it,fresh]=cache.try_emplace(std::make_pair(s,m));
            auto& v=it->second;
            if (fresh) {
                if (m.size()>1) v=pair_integrals(s,m,scale);
                else if (m[0]>0) {
                    v.scalar.uv=m[0];
                    v.scalar.finite=m[0]*(1+std::log(scale*scale/m[0]));
                }
            }
            return &v;
        });
        const auto& x=i<0?t.metric:i==0?t.scalar:j==0?t.vector[i-1]:t.tensor[i-1][j-1];
        if (x.double_pole!=V::number{}) throw std::domain_error("Unexpected charged-current double pole");
        return {{},x.uv,x.ir,x.finite};
    }
};

} // namespace

struct ww_current::data {
    model sm;
    std::string name;
    ew_inputs in;
    fermion_loop lepton;
    input<R> k;
    std::vector<current_path<R>> paths;
    V shift;
    data(const model& table,const std::string& beam,ew_inputs values)
        :sm(table),name(weak_partner(sm,beam)),in(values),lepton(sm,in) {
        Algebra a(&sm.algebra());
        validation::parameters pars;
        for (auto x:in.masses) if (!(x>0 && std::isfinite(x)))
            throw std::invalid_argument("Expected massive charged particles");
        for (const auto& [key,value]:symbolic::bindings(sm,in)) pars[key]=value;
        pars["Pi"]=std::acos(-1.L);
        auto get=[&](Id id) {
            const auto x=validation::evaluate_scalar(a,id,pars);
            if (x.imag()!=0 || !std::isfinite(x.real())) throw std::invalid_argument("Expected real couplings");
            return x.real();
        };
        k=current_inputs<R>(sm,beam,name,a,get);
        paths=current_paths(sm,beam,name,a,k,get);
        const auto ct=electroweak(sm,in).on_shell(ew_sector::bosons);
        shift=2*(V::variation(ct.charge)-V::variation(ct.sine))+V::variation(ct.ww)
            +V::variation(lepton.on_shell(beam).left);
    }
};
ww_current::ww_current(const model& sm,const std::string& beam,ew_inputs in)
    :p(std::make_shared<data>(sm,beam,in)) {}

ww_current_result::spin ww_current_result::helicity(ww_spins h) const {
    return amplitudes.at(ww_detail::index(h));
}

ww_current_result ww_current::evaluate(R s,R z) const {
    const auto& k=p->k;
    if (!(s>4*std::max(k.mass*k.mass,k.mw*k.mw) && std::isfinite(s) && std::abs(z)<1)
        || s==k.mz*k.mz || s==k.mh*k.mh)
        throw std::invalid_argument("Expected nonresonant W pair production at an interior angle");
    const R t=transfer(s,z,k.mass,k.mw);
    const auto partner=partner_factor(p->lepton,p->name,t);
    const auto dual=projected_partner_factor(p->sm,p->in,p->name,t);
    tensors cache{p->in.scale,{}};
    const R norm=1/(16*std::acos(-1.L)*std::acos(-1.L));
    ww_current_result result{};
    for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
        const ww_spins h{i,j,l,r};
        const point<R> v(k,s,z,h);
        auto& o=result.amplitudes[ww_detail::index(h)];
        o.born=v.born;
        o.exchange=v.nu;
        o.partner={v.nu*dual,v.nu*partner};
        o.shifts=v.nu*p->shift;
        ww_detail::sew<R,V>(o,k,v,z,h,p->paths,norm,std::ref(cache),
                            [](R x){return V{{},{},{},x};});
        result.born+=v.born*v.born/4;
        auto collect=[&](V& dest,V x){
            if (!std::isfinite(std::abs(x.uv)+std::abs(x.ir)+std::abs(x.finite)))
                throw std::domain_error("Nonfinite open charged current");
            dest=dest+(v.born/2)*x;
        };
        using set=ww_current_terms<V>;
        for (auto member:{&set::fermion,&set::charged,&set::neutral,&set::scalar,&set::photon,&set::partner}) {
            collect((result.*member).projected,(o.*member).projected);
            collect((result.*member).full,(o.*member).full);
        }
        collect(result.shifts,o.shifts);
        collect(result.loop,o.loop);
    }
    return result;
}
} // namespace hepcat::sm_loop
