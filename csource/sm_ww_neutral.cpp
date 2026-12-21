#include "sm_ww_neutral_kernel.hpp"
#include "sm_ww_tensors.hpp"

namespace hepcat::sm_loop {
namespace {
using R=long double;
using V=ct_value;
using namespace ww_detail;
}

struct ww_neutral::data {
    input<R> k;
    electroweak ew;
    ew_constants ct;
    fermion_constants beam_shift;
    neutral_paths<R> paths;

    static neutral_paths<R> read(input<R>& d,const model& sm,const std::string& beam,ew_inputs in) {
        Algebra a(&sm.algebra());
        validation::parameters pars;
        for (auto x:in.masses) if (!(x>0 && std::isfinite(x)))
            throw std::invalid_argument("Expected massive charged particles");
        for (const auto& [key,value]:symbolic::bindings(sm,in)) pars[key]=value;
        pars["Pi"]=std::acos(-1.L);
        auto get=[&](Id id) {
            const auto x=validation::evaluate_scalar(a,id,pars);
            if (x.imag()!=0 || !std::isfinite(x.real()))
                throw std::invalid_argument("Expected real couplings");
            return x.real();
        };
        d=current_inputs<R>(sm,beam,weak_partner(sm,beam),a,get);
        return neutral_paths<R>(sm,beam,a,get);
    }
    data(const model& sm,const std::string& beam,ew_inputs in)
        :ew(sm,in),ct(ew.on_shell(ew_sector::bosons)),
         beam_shift(fermion_loop(sm,in).on_shell(beam)),paths(read(k,sm,beam,in)) {}

    neutral_shifts<V> shifts(R s) const {
        using Ch=ew_channel;
        auto d=V::variation;
        auto pair=[&](Ch c){return d(ew.self_energy(c,s,ew_sector::bosons).transverse.value);};
        auto current=[&](Ch c){return d(ew.vector_coefficients(c,s,ew_sector::bosons).dyad);};
        return {d(ct.charge),d(ct.sine),d(ct.ww),current(Ch::aa),current(Ch::az),
                pair(Ch::zz)-d(ct.mz2),pair(Ch::hh)-d(ct.mh2),
                d(beam_shift.left),d(beam_shift.right),d(beam_shift.mass)};
    }
};
ww_neutral::ww_neutral(const model& sm,const std::string& beam,ew_inputs in)
    :p(std::make_shared<data>(sm,beam,in)) {}

ww_neutral_result::spin ww_neutral_result::helicity(ww_spins h) const {
    return amplitudes.at(ww_detail::index(h));
}

ww_neutral_result ww_neutral::evaluate(R s,R z) const {
    const auto& k=p->k;
    if (!(s>4*std::max(k.mass*k.mass,k.mw*k.mw) && std::isfinite(s) && std::abs(z)<1)
        || s==k.mz*k.mz || s==k.mh*k.mh)
        throw std::invalid_argument("Expected nonresonant W pair production at an interior angle");
    const auto shifts=p->shifts(s);
    ww_tensors cache{p->ew.inputs().scale,{}};
    const R norm=1/(16*std::acos(-1.L)*std::acos(-1.L));
    ww_neutral_result result{};
    for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
        const ww_spins h{i,j,l,r};
        const point<R> v(k,s,z,h);
        auto& o=result.amplitudes[ww_detail::index(h)];
        o.born=v.born;
        o.exchange=v.photon+v.z+v.higgs;
        neutral_sew<R,V>(o,k,v,z,h,p->paths,shifts,norm,cache,
                         [](R x){return V{{},{},{},x};});
        result.born+=v.born*v.born/4;
        auto collect=[&](V& dest,V x){
            if (!std::isfinite(std::abs(x.uv)+std::abs(x.ir)+std::abs(x.finite)))
                throw std::domain_error("Nonfinite neutral current");
            dest=dest+(v.born/2)*x;
        };
        using set=ww_neutral_terms<V>;
        for (auto member:{&set::fermion,&set::boson,&set::photon}) {
            collect((result.*member).projected,(o.*member).projected);
            collect((result.*member).full,(o.*member).full);
        }
        for (auto member:{&set::bosonic,&set::external,&set::loop}) collect(result.*member,o.*member);
    }
    return result;
}
} // namespace hepcat::sm_loop
