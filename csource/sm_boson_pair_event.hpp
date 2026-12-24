#pragma once
#include "sm_boson_pair_internal.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_tensor_event.hpp"

namespace hepcat::sm_loop::boson_pair_detail {
using R=long double;
using C=ct_value::number;

inline long double mass(const model& sm,const ew_inputs& in,const std::string& field) {
    if (sm.particle(field).mass=="0") return 0;
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    validation::parameters pars;
    for (auto [k,v]:symbolic::bindings(sm,in)) pars[k]=v;
    return validation::evaluate_scalar(a,d.mass(field),pars).real();
}

inline R threshold(const model& m,const ew_inputs& in,const process& mode) {
    if (mode.transfer)
        return std::max(mass(m,in,mode.first)+mass(m,in,mode.incident()),
                        mass(m,in,mode.second)+mass(m,in,mode.scattered()));
    return std::max(mass(m,in,mode.first)+mass(m,in,mode.second),
                    mass(m,in,mode.row)+mass(m,in,mode.column));
}

// All spin choices use the same masses and scalar integrals. No term
// depending on a spin, model, event or subtraction point survives it.
template<class Visit>
void evaluate_event(const model& sm,ew_inputs in,const process& mode,R threshold,R strong,
                    R s,R z,R scale,Visit visit) {
    if (!(scale>0 && std::isfinite(scale))) throw std::invalid_argument("Expected a positive scale");
    in.scale=scale;
    if (!(std::abs(z)<1 && s>threshold*threshold && std::isfinite(s)))
        throw std::invalid_argument("Expected interior kinematics above threshold");
    const auto c=electroweak(sm,in).on_shell();
    std::map<std::string,ew_term> shifts{{"DeltaWeak",c.weak},{"DeltaCosine",c.cosine},
        {"DeltaMW2",c.mw2},{"DeltaWW",c.ww},{"DeltaV",c.vev},{"DeltaMZ2",c.mz2},{"DeltaZA",c.za},{"DeltaZZ",c.zz},{"DeltaZh",c.hh},
        {"DeltaEOverE",c.charge},{"DeltaAA",c.aa},{"DeltaAZ",c.az},
        {"DeltaMh2",c.mh2},{"DeltaTadpole",c.tadpole}};
    moment_detail::tensor_event event(sm,in,s,z,strong);
    for (char x:boson_pair_detail::polarizations(mode.first))
        for (char y:boson_pair_detail::polarizations(mode.second)) {
            std::map<std::string,R> inputs{
                {"LoopInputFirstX",x=='x'},{"LoopInputFirstY",x=='y'},{"LoopInputFirstL",x=='L'},
                {"LoopInputSecondX",y=='x'},{"LoopInputSecondY",y=='y'},{"LoopInputSecondL",y=='L'}};
            const auto phase=(x=='y'?C(0,1):C(1))*(y=='y'?C(0,1):C(1));
            for (int h:{-1,1}) for (int j:{-1,1}) {
                inputs["LoopInputFermion"]=h>0;
                inputs["LoopInputAntifermion"]=j>0;
                visit(boson_pair_result::slot{x,y,h,j},phase,event,shifts,inputs);
            }
        }
}

template<class Spin,class Add>
Spin rotate(const std::map<boson_pair_result::slot,Spin>& linear,int a,int b,int h,int j,Add add) {
    auto pol=[](char x,int h,int dir)->C {
        if (x=='h' || x=='L') return h==0?1:0;
        if (std::abs(h)!=2) return {};
        return (x=='x'?C(-h/2):C(0,-dir))/std::sqrt(2.L);
    };
    bool valid=false;
    Spin out{};
    for (const auto& [key,v]:linear) {
        const auto [x,y,r,s]=key;
        if (r!=h || s!=j) continue;
        auto w=pol(x,a,1)*pol(y,b,-1);
        if (w==C{}) continue;
        valid=true;
        add(out,w,v);
    }
    if (!valid) throw std::invalid_argument("Invalid pair helicity");
    return out;
}
} // namespace hepcat::sm_loop::boson_pair_detail
