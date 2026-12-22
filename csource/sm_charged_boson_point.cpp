#include "sm_charged_boson_point.hpp"
#include "sm_tensor_event.hpp"
#include "sm_gluon_cut.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
void require_scattering(R e,R z,const ew_inputs& in,const std::string& key) {
    auto mass=[&](char b)->R {return b=='A'?0:b=='h'?in.mh:b=='Z'?in.mz:in.mw;};
    if (!(e>2*in.mw && e>mass(key[0])+mass(key[1]) && std::isfinite(e) && std::abs(z)<1))
        throw std::invalid_argument("Expected an open W pair channel and an interior angle");
}
std::map<std::string,ew_term> variations(const model& sm,const ew_inputs& in) {
    const auto sub=electroweak(sm,in).on_shell();
    return {{"DeltaMZ2",sub.mz2},{"DeltaMh2",sub.mh2},{"DeltaTadpole",sub.tadpole},
        {"DeltaV",sub.vev},{"DeltaZZ",sub.zz},{"DeltaZh",sub.hh},{"DeltaAZ",sub.az},
        {"DeltaZA",sub.za},{"DeltaAA",sub.aa},{"DeltaMW2",sub.mw2},{"DeltaWW",sub.ww},
        {"DeltaWeak",sub.weak},{"DeltaCosine",sub.cosine},{"DeltaEOverE",sub.charge}};
}
}

photon_replacement test_photon_replacement(const model& sm,const std::string& key,
        const std::string& spin,R e,R z,const ew_inputs& in) {
    if (std::count(spin.begin(),spin.end(),'q')!=1)
        throw std::invalid_argument("Replace one photon polarization with q");
    const auto f=sew_charged_bosons(sm,key,spin);
    require_scattering(e,z,in,key);
    moment_detail::tensor_event ev(sm,in,e*e,z,model_alpha_s(sm));
    const auto v=ev.evaluate(f.loop,variations(sm,in));
    const auto im=electroweak(sm,in).self_energy(ew_channel::ww,in.mw*in.mw).transverse.value.finite.imag();
    return {ev.evaluate(f.born).finite,v.ir,v.finite,
            v.finite+C(0,im)*ev.evaluate(f.internal_w_derivative).finite};
}

charged_boson_point evaluate_charged_boson(const model& sm,const std::string& key,
                                              R e,R z,const ew_inputs& in) {
    const auto axes=charged_boson_axes(key);
    require_scattering(e,z,in,key);
    const auto shifts=variations(sm,in);
    moment_detail::tensor_event ev(sm,in,e*e,z,model_alpha_s(sm));
    const auto f=sew_charged_bosons(sm,key,"****");
    const moment_detail::prepared_tensor born(f.born),loop(f.loop);
    charged_boson_point point;
    point.born.axes=point.loop.axes=point.soft.axes=axes;
    for(char a:axes[0]) for(char b:axes[1]) for(char c:axes[2]) for(char d:axes[3]) {
        const std::string spin{a,b,c,d};
        std::map<std::string,R> inputs;
        for (unsigned j=0;j<4;++j) for (char axis:axes[j])
            if (axis!='h') inputs["LoopInputAxis"+std::to_string(j)+axis]=spin[j]==axis;
        const auto t=ev.evaluate(born,{},inputs),v=ev.evaluate(loop,shifts,inputs);
        point.uv=std::max(point.uv,std::abs(v.uv));
        if (!(std::isfinite(std::abs(v.ir)) && std::abs(v.uv)<1.e-9L*(1+std::abs(v.finite)+std::abs(t.finite))))
            throw std::domain_error("Residual UV or nonfinite W pair amplitude");
        point.born.linear[spin]=t.finite;
        point.loop.linear[spin]=v.finite;
        point.soft.linear[spin]=v.ir;
    }
    return point;
}
} // namespace hepcat::sm_loop
