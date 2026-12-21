#include "sm_elastic_pair.hpp"
#include "sm_pair_ordered.hpp"
#include "model.hpp"
#include "validation_numeric.hpp"

namespace hepcat::sm_loop {
exchange_pair_expression sew_elastic_pair(const model& sm,const std::string& field,std::array<int,4> h) {
    const auto& f=sm.particle(field);
    if (sm.is_feynman() || sm.has_sewing_flags() || f.name!=field || f.mass=="0" ||
        f.spin2!=1 || f.color!=1)
        throw std::invalid_argument("Expected an elementary massive charged lepton");
    for (int x:h) if (x!=-1 && x!=1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    Algebra a(&sm.algebra());
    auto read=[&](const amp_expression& x){return validation_detail::import_expression(a,x);};
    auto expr=[&](Id x){return amp_expression(a,x,{f.mass,f.mass,f.mass,f.mass});};
    auto sew=[&](bool exchange) {
        const pair_detail::pairing lines{sm,field,field,h,true,exchange};
        const auto weak=lines.weak();
        const auto photon=lines.photons();
        const Id born=read(weak.born);
        if (read(photon.born)!=born) throw std::logic_error("Inconsistent ordered Born projections");
        // The relative sign applies to every sewn product, including
        // wave shifts, products with canceled links and closed insertions.
        const Id sign=a.integer(exchange?-1:1);
        return std::pair{a.mul({sign,born}),a.mul({sign,a.add({read(weak.loop),read(photon.loop)})})};
    };
    const auto [bs,vs]=sew(false);
    const auto [bt,vt]=sew(true);
    return {expr(bs),expr(bt),expr(a.add({bs,bt})),expr(vs),expr(vt),expr(a.add({vs,vt}))};
}
} // namespace hepcat::sm_loop
