#include "sm_boson_pair_event.hpp"

namespace hepcat::sm_loop {
struct boson_pair::data {
    const model& sm;
    ew_inputs in;
    boson_pair_detail::process mode;
    long double threshold,strong;
    moment_detail::prepared_tensor tree,ew,qcd;
    data(const model& m,const std::string& incident,const std::string& field,ew_inputs params,
         const boson_pair_expression& f)
        :sm(m),in(params),mode(boson_pair_detail::order(m,incident,field)),
         threshold(boson_pair_detail::threshold(m,in,mode)),strong(model_alpha_s(m)),
         tree(f.tree),ew(f.ew),qcd(f.qcd) {}
};
boson_pair::boson_pair(const model& sm,const std::string& pair,const std::string& field,ew_inputs in)
        :p(std::make_shared<data>(sm,pair,field,in,boson_pair_detail::all_spins(sm,pair,field))) {}

boson_pair_result boson_pair::evaluate(long double s,long double z) const {
    return evaluate(s,z,p->in.scale);
}

boson_pair_result boson_pair::evaluate(long double s,long double z,long double scale) const {
    boson_pair_result result;
    boson_pair_detail::evaluate_event(p->sm,p->in,p->mode,p->threshold,p->strong,s,z,scale,
            [&](const auto& slot,auto phase,auto& event,const auto& shifts,const auto& inputs) {
        auto& entry=result.linear[slot];
        const auto tree=event.evaluate(p->tree,{},inputs).finite;
        entry.ew=phase*event.evaluate(p->ew,shifts,inputs);
        entry.qcd=phase*event.evaluate(p->qcd,{},inputs);
        entry.ew.tree=entry.qcd.tree=phase*tree;
    });
    return result;
}

boson_pair_spin boson_pair_result::helicity(int a,int b,int h,int j) const {
    return boson_pair_detail::rotate(linear,a,b,h,j,[](auto& out,auto w,const auto& v) {
        out.ew=out.ew+w*v.ew;
        out.qcd=out.qcd+w*v.qcd;
    });
}
} // namespace hepcat::sm_loop
