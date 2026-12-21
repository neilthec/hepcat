#include "sm_pair_vertex.hpp"
#include "sm_triangle.hpp"
#include "sm_weak_sewing.hpp"
#include "validation_numeric.hpp"

#include <array>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;

// Compile the symbolic projection once. Both fermion lines use these
// same five expressions with independent masses and moment bindings.
struct projection {
    Algebra a;
    using series=std::array<Id,4>;
    pair_vertex_terms<series> terms;
    projection() {
        const auto f=sew_pair_vertex();
        auto node=[&](const amp_expression& x){return validation_detail::import_expression(a,x);};
        auto ids=[&](const open_series& x){
            return series{node(x.uv),node(x.double_pole),node(x.single_pole),node(x.finite)};
        };
        terms={ids(f.vector),ids(f.axial),ids(f.momentum),ids(f.scalar),ids(f.pseudoscalar)};
    }
    pair_vertex operator()(const validation::parameters& p) const {
        auto value=[&](Id i){return validation::evaluate_scalar(a,i,p);};
        auto get=[&](const series& x){
            return open_value{value(x[0]),value(x[1]),value(x[2]),value(x[3])};
        };
        return {get(terms.vector),get(terms.axial),get(terms.momentum),
                get(terms.scalar),get(terms.pseudoscalar)};
    }
};

pair_vertex evaluate(R m,R s,R mu,C& j0) {
    const R m2=m*m;
    if (!(m>0 && m2>0 && std::isfinite(m2) && std::isfinite(s) &&
          mu>0 && std::isfinite(mu) && s!=4*m2))
        throw std::invalid_argument("Require positive mass and scale, finite invariant off threshold");
    const auto triangle=soft_current_triangle(m2,m2,s,mu);
    j0=2.L*triangle[0];
    const R lm=2*std::log(mu/m);
    // Integrating d[(u-1/2) log(mu²/b)]/du gives the remaining moment
    // without evaluating the difference 1-beta for a very light mass.
    const C log=lm+2+(s-4*m2)*triangle[0];
    const validation::parameters values{{"LoopM",m},{"LoopS",s},{"LoopMassLog",lm},
        {"LoopLog",log},{"LoopJ0",2.L*triangle[0]},{"LoopJLog",2.L*triangle[1]}};
    static thread_local const projection basis;
    return basis(values);
}

} // namespace

pair_vertex evaluate_pair_vertex(R m,R s,R mu) {
    C j0;
    return evaluate(m,s,mu,j0);
}

std::array<open_value,5> pair_detail::vertex_moments(R m,R s,R mu) {
    C j0;
    const auto v=evaluate(m,s,mu,j0);
    const auto slope=sewing_detail::bubble_moments(m*m,m*m,s,mu*mu)[0].slope.finite;
    const open_value angular{{},{},{},1.5L*j0-2.L*slope};
    return {v.vector,v.axial,v.momentum,v.scalar,angular};
}
} // namespace hepcat::sm_loop
