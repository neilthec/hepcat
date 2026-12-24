#include "sm_gluon_quark_internal.hpp"
#include "sm_boson_pair_event.hpp"

namespace hepcat::sm_loop {
using R=long double;
using C=ct_value::number;
namespace {
using moment=moment_detail::tensor_laurent;
void add(moment& r,C x,const moment& t) {
    r.uv+=x*t.uv;
    r.ir2+=x*t.ir2;
    r.ir+=x*t.ir;
    r.finite+=x*t.finite;
}
void add(gluon_quark_spin& r,C x,const gluon_quark_spin& t) {
    r.tree+=x*t.tree;
    add(r.ew,x,t.ew);
    add(r.qcd,x,t.qcd);
}
} // namespace

struct gluon_quark::data {
    const model& sm;
    ew_inputs in;
    boson_pair_detail::process mode;
    R threshold,strong;
    struct color {
        moment_detail::prepared_tensor tree,ew,qcd;
        explicit color(const boson_pair_expression& f):tree(f.tree),ew(f.ew),qcd(f.qcd) {}
    };
    std::vector<color> terms;
    data(const model& m,const std::string& pair,const std::string& field,ew_inputs params)
        :sm(m),in(params),mode(gluon_quark_detail::order(m,pair,field)),
         threshold(boson_pair_detail::threshold(m,in,mode)),strong(model_alpha_s(m)) {
        for (const auto& c:gluon_quark_detail::all_spins(m,pair,field)) terms.emplace_back(c);
    }
};

gluon_quark::gluon_quark(const model& sm,const std::string& pair,const std::string& field,ew_inputs in)
    :p(std::make_shared<data>(sm,pair,field,in)) {}

gluon_quark_result gluon_quark::evaluate(R s,R z) const {return evaluate(s,z,p->in.scale);}
gluon_quark_result gluon_quark::evaluate(R s,R z,R scale) const {
    gluon_quark_result result;
    if (p->mode.transfer) {
        const unsigned colors=p->mode.first=="G.+"?8:1;
        result.beam_states=colors*3*2*boson_pair_detail::polarizations(p->mode.first).size();
    }
    boson_pair_detail::evaluate_event(p->sm,p->in,p->mode,p->threshold,p->strong,s,z,scale,
            [&](const auto& slot,C phase,auto& event,const auto& shifts,const auto& inputs) {
        auto& entries=result.linear[slot];
        for (auto& term:p->terms) {
            auto& r=entries.emplace_back();
            r.tree=phase*event.evaluate(term.tree,{},inputs).finite;
            add(r.ew,phase,event.evaluate_laurent(term.ew,shifts,inputs));
            add(r.qcd,phase,event.evaluate_laurent(term.qcd,{},inputs));
        }
    });
    return result;
}

gluon_quark_colors gluon_quark_result::helicity(int a,int b,int h,int j) const {
    return boson_pair_detail::rotate(linear,a,b,h,j,[](auto& out,C w,const auto& v) {
        out.resize(v.size());
        for (unsigned i=0;i<v.size();++i) add(out[i],w,v[i]);
    });
}

gluon_quark_spin interfere(const gluon_quark_colors& v) {
    if (v.size()!=1 && v.size()!=3) throw std::invalid_argument("Expected one or two external gluons");
    // Inner products of the three color tensors, summed over all colors.
    // In particular an EW singlet correction interferes with both orders.
    constexpr R gram[3][3]={{16.L/3,-2.L/3,4},{-2.L/3,16.L/3,4},{4,4,24}};
    gluon_quark_spin result;
    for (unsigned i=0;i<v.size();++i) for (unsigned j=0;j<v.size();++j) {
        const C a=(v.size()==1?4:gram[i][j])*std::conj(v[i].tree);
        result.tree+=a*v[j].tree;
        add(result.ew,2.L*a,v[j].ew);
        add(result.qcd,2.L*a,v[j].qcd);
    }
    return result;
}

gluon_quark_spin gluon_quark_result::sum() const {
    if (linear.empty()) throw std::invalid_argument("No spin data to sum");
    const auto colors=linear.begin()->second.size()==1?8:64;
    gluon_quark_spin out;
    const R average=beam_states?1.L/beam_states:4.L/(colors*linear.size());
    for (const auto& [slot,v]:linear) add(out,average,interfere(v));
    return out;
}
} // namespace hepcat::sm_loop
