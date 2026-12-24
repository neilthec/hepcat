#include "sm_charged_boson_point.hpp"
#include "sm_charged_boson_order.hpp"
#include "sm_tensor_event.hpp"
#include "sm_gluon_cut.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <atomic>
#include <future>
#include <vector>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
void require_scattering(R e,R z,const ew_inputs& in,const std::string& key) {
    auto mass=[&](char b)->R {return b=='A'?0:b=='h'?in.mh:b=='Z'?in.mz:in.mw;};
    const auto code=charged_detail::order(key).code;
    if (!(e>mass(code[2])+mass(code[3]) && e>mass(code[0])+mass(code[1]) &&
          std::isfinite(e) && std::abs(z)<1))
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

struct charged_boson_kernel::state {
    const model& sm;
    std::string key;
    ew_inputs in;
    std::array<std::string,4> axes;
    std::map<std::string,ew_term> shifts;
    moment_detail::prepared_tensor born,loop;
    std::vector<std::string> spins;
    std::vector<std::map<std::string,R>> inputs;

    state(const model& sm,const std::string& key,const ew_inputs& in,const charged_boson_formula& f)
        :sm(sm),key(key),in(in),axes(charged_boson_axes(key)),shifts(variations(sm,in)),
         born(f.born),loop(f.loop) {
        for(char a:axes[0]) for(char b:axes[1]) for(char c:axes[2]) for(char d:axes[3]) {
            const std::string spin{a,b,c,d};
            spins.push_back(spin);
            auto& values=inputs.emplace_back();
            for (unsigned j=0;j<4;++j) for (char axis:axes[j])
                if (axis!='h') values["LoopInputAxis"+std::to_string(j)+axis]=spin[j]==axis;
        }
    }
};

charged_boson_kernel::charged_boson_kernel(const model& sm,const std::string& key,const ew_inputs& in)
    :p(std::make_shared<state>(sm,key,in,sew_charged_bosons(sm,key,"****"))) {}

charged_boson_point charged_boson_kernel::evaluate(R e,R z,unsigned workers) const {
    require_scattering(e,z,p->in,p->key);
    if (!workers) throw std::invalid_argument("Expected a positive spin worker count");
    const unsigned count=p->spins.size();
    std::vector<neutral_spin> values(count);
    std::vector<R> residuals(count);
    auto project=[&](moment_detail::tensor_event& event,unsigned i) {
        const auto t=event.evaluate(p->born,{},p->inputs[i]);
        const auto v=event.evaluate(p->loop,p->shifts,p->inputs[i]);
        residuals[i]=std::abs(v.uv);
        if (!(std::isfinite(std::abs(v.ir)) && residuals[i]<1.e-9L*(1+std::abs(v.finite)+std::abs(t.finite))))
            throw std::domain_error("Residual UV or nonfinite W pair amplitude");
        values[i]={t.finite,v.finite,v.ir};
    };

    // The first spin populates the moment tables at this point. Each
    // worker can extend its own copy if a different projection needs
    // additional ranks. The COLLIER bridge serializes any such calls.
    moment_detail::tensor_event event(p->sm,p->in,e*e,z,model_alpha_s(p->sm));
    project(event,0);
    std::atomic<unsigned> next{1};
    auto work=[&](moment_detail::tensor_event& local) {
        for (;;) {
            const auto i=next.fetch_add(1,std::memory_order_relaxed);
            if (i>=count) return;
            project(local,i);
        }
    };
    std::vector<std::future<void>> tasks;
    for (unsigned i=1;i<std::min(workers,count-1);++i)
        tasks.push_back(std::async(std::launch::async,[&,local=event]() mutable {work(local);}));
    work(event);
    for (auto& task:tasks) task.get();

    charged_boson_point point;
    point.born.axes=point.loop.axes=point.soft.axes=p->axes;
    for (unsigned i=0;i<count;++i) {
        const auto& spin=p->spins[i];
        point.uv=std::max(point.uv,residuals[i]);
        point.born.linear[spin]=values[i].born;
        point.loop.linear[spin]=values[i].loop;
        point.soft.linear[spin]=values[i].ir;
    }
    return point;
}

charged_boson_point evaluate_charged_boson(const model& sm,const std::string& key,
                                              R e,R z,const ew_inputs& in) {
    return charged_boson_kernel(sm,key,in).evaluate(e,z);
}
} // namespace hepcat::sm_loop
