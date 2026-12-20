#include "sm_pair_photon.hpp"
#include "sm_pair_photon_algebra.hpp"

namespace hepcat::sm_loop {
namespace {
using R=long double;
using numeric_matrix=pair_detail::dyad<std::complex<R>>;

using namespace photon_detail;

template<class T,class Get>
pair_photon_parameters<T> settings(const massive_pair_formula& f,const model& sm,
                                   T s,T mz2,Get get) {
    const auto& b=f.incident;
    const auto& a=f.final;
    const T e=get(b[0].left.tree);
    const int colors=std::abs(sm.particle(f.field).color), divisor=e==0?1:4;
    T weight;
    if constexpr (std::is_same_v<T,scalar>) weight={*s.arena,s.arena->exact(mpq_class(colors,divisor))};
    else weight=T(colors)/divisor;
    return {s,get(a[1].photon.value().vertex.mass),mz2,
            e,get(a[0].left.tree),get(b[1].left.tree),get(b[1].right.tree),
            get(a[1].left.tree),get(a[1].right.tree),weight};
}
} // namespace

pair_photon_evaluator make_pair_photon(const massive_pair_formula& f,const model& sm,
                                       R s,ew_inputs in) {
    validation::parameters values;
    for (const auto& [name,v]:symbolic::bindings(sm,in)) values[name]=v;
    Algebra a;
    auto get=[&](const amp_expression& e) {
        const auto value=validation::evaluate_scalar(a,validation_detail::import_expression(a,e),values);
        if (value.imag()!=0 || !std::isfinite(value.real()))
            throw std::invalid_argument("Real finite pair couplings required");
        return value.real();
    };
    const auto& beam=sm.particle(f.beam);
    if (beam.mass!="0" && values.at(beam.mass).real()!=0)
        throw std::invalid_argument("The incident lepton must be massless");
    const auto p=settings(f,sm,s,in.mz*in.mz,get);
    if (!(p.m>0 && std::isfinite(s) && s>4*p.m*p.m && s!=p.mz2))
        throw std::invalid_argument("Require open pair phase space away from the Z pole");
    return {p};
}

pair_photon_evaluator::terms pair_photon_evaluator::operator()(R x,R y,R z,R phi) const {
    return pair_photon_kernel<R,numeric_matrix>(*this,x,y,z,phi);
}
pair_photon_evaluator::terms pair_photon_evaluator::scaled(R x,R y,R z,R phi) const {
    return pair_photon_kernel<R,numeric_matrix>(*this,x,y,z,phi,true);
}

pair_photon_terms<amp_expression> sew_pair_photon(const massive_pair_formula& f,const model& sm) {
    Algebra a(&sm.algebra());
    auto get=[&](const amp_expression& e){return scalar(a,validation_detail::import_expression(a,e));};
    auto atom=[&](const char* name){return scalar(a,a.atom(name));};
    const auto mz=scalar(a,a.parse(sm.particle("Z").mass));
    const auto p=settings(f,sm,atom("LoopS"),mz*mz,get);
    const auto v=pair_photon_kernel<scalar,pair_detail::dyad<cartesian>,cartesian>(
        p,atom("LoopX"),atom("LoopY"),atom("LoopCosTheta"),atom("LoopPhi"));
    const auto& m=sm.particle(f.field).mass;
    auto expr=[&](scalar x){return amp_expression(a,x.get(a),{"0","0",m,m,"0"});};
    return {expr(v.initial),expr(v.final),expr(v.interference),expr(v.total)};
}
} // namespace hepcat::sm_loop
