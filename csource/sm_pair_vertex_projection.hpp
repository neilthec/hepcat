#pragma once
#include "sm_pair_photon_algebra.hpp"
#include "sm_pair_vertex.hpp"

namespace hepcat::sm_loop::photon_detail {
// Attach the final mass to the angular moments before combining the
// vertex with the Born projection. UV and double poles cancel separately.
inline scalar attach(Algebra& a,const pair_vertex_formula& form,const std::array<scalar,5>& weights,
                      scalar m,scalar s) {
    using S=scalar;
    std::map<Id,Id> memo{{a.atom("LoopM"),m.get(a)},{a.atom("LoopS"),s.get(a)}};
    for (std::string name:{"J0","JLog","Log","MassLog"})
        memo[a.atom("Loop"+name)]=a.call("LoopPair"+name,{m.get(a),s.get(a)});
    auto bind=[&](auto& self,Id id)->Id {
        const auto i=memo.find(id);
        if (i!=memo.end()) return i->second;
        auto n=a.node(id);
        if (n.args.empty() || n.head=="ModelParameter") return id;
        for (auto& x:n.args) x=self(self,x);
        return memo[id]=a.call(n.head,n.args);
    };
    auto read=[&](const amp_expression& x){
        return S(a,bind(bind,validation_detail::import_expression(a,x)));
    };
    S result;
    unsigned j=0;
    const S eps(a,a.atom("LoopEpsilon"));
    for (const auto* v:{&form.vector,&form.axial,&form.momentum,&form.scalar,&form.pseudoscalar}) {
        if (!(read(v->uv)==0) || !(read(v->double_pole)==0))
            throw std::logic_error("Unexpected UV or double pole on the massive line");
        result=result+weights[j++]*(read(v->finite)+read(v->single_pole)/eps);
    }
    return result;
}
} // namespace hepcat::sm_loop::photon_detail
