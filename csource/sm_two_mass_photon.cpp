#include "sm_two_mass_photon.hpp"
#include "sm_pair_photon_algebra.hpp"
#include "sm_pair_virtual.hpp"
#include "sm_pair_virtual_spin.hpp"
#include "sm_pair_vertex.hpp"

namespace hepcat::sm_loop {
namespace {
using R=long double;
using matrix=pair_detail::dyad<std::complex<R>>;
using namespace photon_detail;

// Obtain masses, charge signs, chiral coefficients and Higgs couplings
// directly from the elementary ends. No higher entries are required.
template<class T,class Convert>
two_mass_parameters<T> inputs(const model& sm,const std::string& beam,
                               const std::string& field,Algebra& a,T s,Convert get) {
    const auto& f=sm.particle(beam);
    const auto& g=sm.particle(field);
    if (!(f.name==beam && field==g.name && beam!=field && f.spin2==1 && g.spin2==1 &&
          f.color==1 && f.mass!="0" && g.mass!="0"))
        throw std::invalid_argument("Expected a massive lepton beam and distinct massive charged pair");
    symbolic::inputs ends(sm,a);
    const auto b=ends.coupling(f,f,"Z"),v=ends.coupling(g,g,"Z");
    const auto u=ends.coupling(f,f,"A.+"),w=ends.coupling(g,g,"A.+");
    const auto h=ends.coupling(f,f,"h"),y=ends.coupling(g,g,"h");
    if (u.first!=u.second || w.first!=w.second || h.first!=h.second || y.first!=y.second)
        throw std::invalid_argument("Expected a vector electric coupling and scalar Higgs coupling");
    const T z=get(ends.mass("Z")),mh=get(ends.mass("h"));
    const T weight=get(a.exact(mpq_class(std::abs(g.color),4)));
    return {{s,get(ends.mass(field)),z*z,get(u.first),get(w.first),get(b.first),get(b.second),
             get(v.first),get(v.second),weight},
            get(ends.mass(beam)),mh*mh,get(h.first),get(y.first)};
}
} // namespace

two_mass_evaluator make_two_mass_photon(const model& sm,const std::string& beam,
                                         const std::string& field,R s,ew_inputs in) {
    Algebra a(&sm.algebra());
    validation::parameters values;
    for (const auto& [name,v]:symbolic::bindings(sm,in)) values[name]=v;
    auto get=[&](Id i) {
        const auto value=validation::evaluate_scalar(a,i,values);
        if (value.imag()!=0 || !std::isfinite(value.real()))
            throw std::invalid_argument("Expected real finite masses and couplings");
        return value.real();
    };
    const auto p=inputs(sm,beam,field,a,s,get);
    pair_detail::require_two_mass(p);
    return {p};
}
R two_mass_evaluator::born(R z) const {
    return two_mass_born<R,matrix>(*this,z);
}
two_mass_evaluator::terms two_mass_evaluator::operator()(R x,R y,R z,R phi) const {
    return two_mass_photon_kernel<R,matrix>(*this,x,y,z,phi);
}
two_mass_evaluator::terms two_mass_evaluator::scaled(R x,R y,R z,R phi) const {
    return two_mass_photon_kernel<R,matrix>(*this,x,y,z,phi,true);
}
two_mass_evaluator::terms two_mass_evaluator::scaled_at_angle(R x,R y,R z,R sine,R phi) const {
    return two_mass_photon_at_angle<R,matrix>(*this,x,y,z,sine,phi,true);
}

two_mass_expression sew_two_mass_photon(const model& sm,const std::string& beam,
                                         const std::string& field) {
    Algebra a(&sm.algebra());
    auto get=[&](Id i){return scalar(a,i);};
    auto atom=[&](const char* name){return get(a.atom(name));};
    const auto p=inputs(sm,beam,field,a,atom("LoopS"),get);
    const auto z=atom("LoopCosTheta");
    using dyad=pair_detail::dyad<cartesian>;
    const auto born=two_mass_born<scalar,dyad,cartesian>(p,z);
    const auto v=two_mass_photon_kernel<scalar,dyad,cartesian>(
        p,atom("LoopX"),atom("LoopY"),z,atom("LoopPhi"));
    const auto& m=sm.particle(field).mass;
    const auto& n=sm.particle(beam).mass;
    auto real=[&](scalar x){return amp_expression(a,x.get(a),{n,n,m,m,"0"});};
    // Relative rapidity integral on each pair of external spinor ends.
    // x = cosh(eta). Retain the complete endpoint factor before integration.
    auto cusp=[&](scalar x) {
        const auto d=sqrt(x*x-1);
        return x*get(a.call("Log",{(x+d).get(a)}))/d-1;
    };
    const auto mi=p.beam_mass,mf=p.m,qi=p.beam_charge,qf=p.final_charge;
    const auto dy=sqrt((p.s-4*mi*mi)*(p.s-4*mf*mf))*z;
    const auto pi=atom("Pi");
    const auto pole=-born/(4*pi*pi)*(
        qi*qi*cusp(p.s/(2*mi*mi)-1)+qf*qf*cusp(p.s/(2*mf*mf)-1)
        +2*qi*qf*(cusp((p.s-dy)/(4*mi*mf))-cusp((p.s+dy)/(4*mi*mf))));
    return {amp_expression(a,born.get(a),{n,n,m,m}),amp_expression(a,pole.get(a),{n,n,m,m}),
            {real(v.initial),real(v.final),real(v.interference),real(v.total)}};
}

pair_virtual_expression sew_pair_virtual(const model& sm,const std::string& beam,
                                         const std::string& field,std::array<int,4> h) {
    for (auto sign:h) if (sign!=1 && sign!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    Algebra a(&sm.algebra());
    auto get=[&](Id i){return scalar(a,i);};
    auto atom=[&](const char* name){return get(a.atom(name));};
    const auto s=atom("LoopS"),pi=atom("Pi"),eps=atom("LoopEpsilon");
    const auto k=inputs(sm,beam,field,a,s,get);
    const pair_detail::virtual_spin<scalar> spin(k,atom("LoopCosTheta"),h);
    const auto p=spin.vertices();
    const auto form=sew_pair_vertex();
    auto project=[&](const auto& weights,scalar m,scalar charge) {
        // Bind moments separately for the two different fermion masses.
        std::map<Id,Id> memo{{a.atom("LoopM"),m.node}};
        for (std::string name:{"J0","JLog","Log","MassLog"})
            memo[a.atom("Loop"+name)]=a.call("LoopPair"+name,{m.node,s.node});
        auto bind=[&](auto& self,Id id)->Id {
            const auto i=memo.find(id);
            if (i!=memo.end()) return i->second;
            auto n=a.node(id);
            if (n.args.empty() || n.head=="ModelParameter") return id;
            for (auto& x:n.args) x=self(self,x);
            return memo[id]=a.call(n.head,n.args);
        };
        auto expr=[&](const amp_expression& x){return get(bind(bind,validation_detail::import_expression(a,x)));};
        scalar result;
        int i=0;
        for (const auto* v:{&form.vector,&form.axial,&form.momentum,&form.scalar,&form.pseudoscalar})
            result=result+weights[i++]*(expr(v->finite)+expr(v->single_pole)/eps);
        return charge*charge*result/(16*pi*pi);
    };
    const auto initial=project(p.first,k.beam_mass,k.beam_charge);
    const auto final=project(p.second,k.m,k.final_charge);
    const auto n2=k.beam_mass*k.beam_mass,m2=k.m*k.m;
    scalar joined;
    pair_detail::connections([&](pair_detail::connection c) {
        const auto t=spin.transfer(c.crossed);
        const auto A=spin.mass2(c.first),B=spin.mass2(c.second);
        spin.sew(c,[&](int i,int j,scalar weight) {
            if (weight==0) return;
            const auto integral=a.call("LoopPairD",{a.integer(i),a.integer(j),
                n2.node,n2.node,m2.node,m2.node,s.node,t.node,
                A.get(a),n2.node,B.get(a),m2.node});
            joined=joined+weight*get(integral);
        });
    });
    joined=joined/(16*pi*pi);
    const auto& n=sm.particle(beam).mass;
    const auto& m=sm.particle(field).mass;
    auto expr=[&](scalar x){return amp_expression(a,x.get(a),{n,n,m,m});};
    return {expr(p.tree),expr(initial),expr(final),expr(joined),expr(initial+final+joined)};
}
} // namespace hepcat::sm_loop
