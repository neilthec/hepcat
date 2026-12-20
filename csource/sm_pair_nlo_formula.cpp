#include "sm_pair_nlo.hpp"
#include "validation_numeric.hpp"
#include "model.hpp"
#include <utility>

namespace hepcat::sm_loop {

pair_nlo_expression sew_pair_nlo(const model& sm,const std::string& beam,
                                 const std::string& field,std::array<int,4> helicity) {
    auto w=sew_pair_weak(sm,beam,field,helicity);
    auto g=sew_pair_virtual(sm,beam,field,helicity);
    Algebra a(&sm.algebra());
    auto read=[&](const amp_expression& e){return validation_detail::import_expression(a,e);};
    if (read(w.born)!=read(g.born))
        throw std::logic_error("Different Born conventions in the weak and photon amplitudes");
    const auto& n=sm.particle(beam).mass;
    const auto& m=sm.particle(field).mass;
    const auto total=a.add({read(g.loop),read(w.loop)});
    return {std::move(w.born),std::move(g.loop),std::move(w.loop),
            amp_expression(a,total,{n,n,m,m})};
}
} // namespace hepcat::sm_loop
