#include "sm_massive_photon.hpp"
#include "sm_real_pair.hpp"
#include "sm_symbolic_inputs.hpp"

#include <cmath>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
const R pi=std::acos(-1.L);

// Bind the formal mass of symbolic_real_pair to the model slot. The
// second substitution below gives its exact decay-frame density.
Id replace(Algebra& a,Id root,const std::map<Id,Id>& replacements) {
    auto it=replacements.find(root);
    if (it!=replacements.end()) return it->second;
    const auto& n=a.node(root);
    if (n.args.empty() || n.head=="ModelParameter") return root;
    auto args=n.args;
    for (auto& child:args) child=replace(a,child,replacements);
    return args==n.args?root:a.call(n.head,args);
}

R parent_square(const std::string& boson,const ew_inputs& in) {
    if (boson=="Z") return in.mz*in.mz;
    if (boson=="h") return in.mh*in.mh;
    throw std::invalid_argument("Expected an on-shell Z or h");
}
} // namespace

massive_photon_formula sew_massive_photon(const model& sm,const std::string& field,
                                         const std::string& boson) {
    auto line=sew_open_line(sm,field,boson,fermion_sector::qed);
    const auto& f=sm.particle(field);
    if ((boson!="Z" && boson!="h" && boson!="A.+") || f.mass=="0")
        throw std::invalid_argument("Need a massive charged pair from a neutral current");
    const auto& parent=sm.particle(boson);
    Algebra a(&sm.algebra());
    auto get=[&](const amp_expression& x){return validation_detail::import_expression(a,x);};
    auto two=[&](Id x){ return amp_expression(a,x,{f.mass,f.mass,parent.mass}); };
    auto sq=[&](Id x){return a.pow(x,2);};
    auto minus=[&](Id x,Id y){return a.add({x,a.mul({a.integer(-1),y})});};
    auto root=[&](Id x){return a.call("Power",{x,a.exact(mpq_class(1,2))});};
    const auto s=a.atom("LoopS"),m=get(line.mass),m2=sq(m);
    const auto v2=sq(get(line.primary_coupling)),a2=sq(get(line.axial_coupling));
    const auto norm=get(line.loop_factor),nc=a.integer(line.colors),pi2=sq(a.atom("Pi"));
    const auto zero=a.integer(0),one=a.integer(1),half=a.exact(mpq_class(1,2));
    const auto phase=minus(s,a.mul({a.integer(4),m2}));

    // The extra like-end spinor product changes only the electric
    // projection. Its weight has no 1/m after collecting terms.
    const auto spin=a.exact(mpq_class(4,3));
    const auto primary=line.scalar?a.mul({a.integer(2),nc,v2,phase}):
        a.mul({spin,nc,v2,a.add({s,a.mul({a.integer(2),m2})})});
    const auto axial=line.scalar?zero:a.mul({spin,nc,a2,phase});
    const auto momentum=line.scalar?zero:a.mul({a.exact(mpq_class(-2,3)),nc,v2,m,phase});
    const auto born=a.add({primary,axial});
    const auto twice=a.mul({a.integer(2),norm});
    auto projection=[&](amp_expression open_series::* part) {
        const auto sum=a.add({a.mul({primary,get(line.primary.*part)}),
                              a.mul({axial,get(line.axial.*part)}),
                              a.mul({momentum,get(line.momentum.*part)})});
        return two(a.mul({twice,a.call("LoopRealPart",{sum})}));
    };

    const auto real=symbolic_real_pair();
    const auto pair=line.scalar?a.mul({v2,get(real.scalar)}):
        a.add({a.mul({v2,get(real.vector)}),a.mul({a2,get(real.axial)})});
    const auto square=a.mul({nc,a.integer(16),pi2,norm,replace(a,pair,{{a.atom("m"),m}})});

    // x=2 E_gamma/sqrt(s), z=cos(theta) in the recoiling pair frame.
    // Soft subtraction extends to x_max=beta^2 in the symbolic result.
    const auto x=a.atom("x"),z=a.atom("z"),z2=sq(z);
    const auto b2=a.mul({phase,a.pow(s,-1)});
    const auto speed=root(a.mul({minus(b2,x),a.pow(minus(one,x),-1)}));
    const auto angle=a.mul({speed,z}),e=a.mul({half,s,x});
    const auto event=replace(a,square,{{a.atom("s13"),a.mul({e,minus(one,angle)})},
                                       {a.atom("s23"),a.mul({e,a.add({one,angle})})}});
    const auto W=a.mul({a.integer(4),b2,minus(one,z2),a.pow(minus(one,a.mul({b2,z2})),-2)});
    const auto soft=a.mul({twice,born,W});
    const auto log_arg=a.mul({s,sq(b2),minus(one,z2),a.exact(mpq_class(1,4)),a.pow(a.atom("mu2"),-1)});
    const auto density=a.mul({s,x,speed,event,a.pow(root(b2),-1),a.pow(pi2,-1),a.exact(mpq_class(1,32))});
    return {field,boson,line,amp_expression(a,square,{f.mass,f.mass,"0",parent.mass}),
            two(born),projection(&open_series::single_pole),projection(&open_series::finite),
            {two(a.mul({a.exact(mpq_class(-1,2)),soft})),two(a.mul({half,soft,a.call("Log",{log_arg})})),
             two(minus(density,a.mul({soft,a.pow(x,-1)})))}};
}

R radiative_square(const massive_photon_formula& formula,const model& sm,ew_inputs in,R s13,R s23) {
    return radiative_square_at(formula,sm,parent_square(formula.boson,in),in,s13,s23);
}

R radiative_square_at(const massive_photon_formula& formula,const model& sm,R s,ew_inputs in,R s13,R s23) {
    // Only Born couplings are needed here. Avoid computing virtual
    // form factors for each three-body phase-space point.
    Algebra a;
    validation::parameters p;
    for (const auto& [key,value]:symbolic::bindings(sm,in)) p[key]=value;
    auto value=[&](const amp_expression& x) {
        return validation::evaluate_scalar(a,validation_detail::import_expression(a,x),p).real();
    };
    const auto& line=formula.vertex;
    const auto m=value(line.mass),v=value(line.primary_coupling),ax=value(line.axial_coupling);
    if (!(m>0 && s>4*m*m)) throw std::invalid_argument("Need an open massive channel");
    const auto real=real_pair(s,m,s13,s23);
    const R sum=line.scalar?v*v*real.scalar:v*v*real.vector+ax*ax*real.axial;
    return 16*pi*pi*value(line.loop_factor)*line.colors*sum;
}

massive_photon_result evaluate_massive_photon(const massive_photon_formula& formula,const model& sm,
                                               ew_inputs in,R fraction) {
    return evaluate_massive_photon_at(formula,sm,parent_square(formula.boson,in),in,fraction);
}

massive_photon_result evaluate_massive_photon_at(const massive_photon_formula& formula,const model& sm,
                                                 R s,ew_inputs in,R fraction) {
    const auto f=evaluate_open_line(formula.vertex,sm,s,in);
    const auto x=decay_projection(f);
    const auto rate=inclusive_pair(formula.vertex,sm,s,in,model_alpha_s(sm),fraction);
    const R norm=2*f.loop_factor*x.born;
    // Integral of -W/2. Use acosh(M/(2m)) to resolve light fermions
    // without constructing the small difference 1-beta.
    const R b2=1-4*f.mass*f.mass/s,beta=std::sqrt(b2);
    const R pole=b2<1.e-5L ? -2*b2*(4.L/3+b2*(8.L/15+b2*12.L/35)) :
        2*(1-(1+b2)*std::acosh(std::sqrt(s)/(2*f.mass))/beta);
    return {f,x.born,norm*x.ratio.double_pole.real(),norm*x.ratio.single_pole.real(),
            norm*x.ratio.finite.real(),{0,norm*pole,norm*(rate.soft_finite+rate.real_remainder)},
            rate.born_width,rate.width};
}
} // namespace hepcat::sm_loop
