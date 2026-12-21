#include "sm_gluon_cut.hpp"
#include "loop_sewing.hpp"
#include "sm_gluon_loop.hpp"
#include "sm_moment_evaluator.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_vacuum.hpp"

#include <cmath>
#include <set>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
const R pi=std::acos(-1.L);

void require(bool ok,const char* why) {
    if (!ok) throw std::invalid_argument(why);
}

void parameters(R s,R mu,R alpha) {
    require(std::isfinite(s) && s!=0,"The effective gluon coefficient needs a nonzero virtuality");
    require(mu>0 && mu*mu>0 && std::isfinite(mu*mu),"Invalid gluon subtraction scale");
    require(alpha>=0 && std::isfinite(alpha),"Invalid strong coupling");
}

// Check both three-gluon helicity seeds and the two minimal quark
// emissions. The loop inventory determines the massive thresholds.
// The one-link massless contact is scaleless in dimensional regularization.
std::set<std::string> channels(const model& sm) {
    (void)symbolic_gluon_cut(sm);
    std::set<std::string> matter;
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    unsigned pairs=0,contacts=0;
    plan.for_each_cycle({"G.+","G.-"},[&](const loop_sewing::cycle& c) {
        const auto& p=sm.particle(c.corners.front().next);
        const auto& q=sm.particle(c.corners.back().next);
        require(p.name==q.name,"Unexpected mixed color product in the gluon cut");
        if (c.closed_fermion) {
            require(c.corners.size()==2 && c.symmetry_divisor==1 && p.spin2==1 &&
                    p.color==3 && p.mass!="0","Expected one massive fundamental pair");
            require(matter.insert(p.name).second,"Duplicated gluon matter channel");
        } else {
            require(p.color==8 && p.mass=="0" && p.spin2==2 && c.symmetry_divisor==2,
                    "Expected identical massless adjoint states");
            if (c.corners.size()==1) ++contacts;
            else if (c.corners.size()==2) ++pairs;
            else throw std::invalid_argument("Unexpected adjoint loop length");
        }
        return true;
    },opt);
    require(pairs==1 && contacts==1 && !matter.empty(),"Incomplete elementary gluon products");
    return matter;
}

// The generic bubble evaluator requests derivatives as well. At threshold
// the derivative diverges, but the value is finite. Integrate log|1-2x|
// directly for those moments, without displacing the threshold.
void threshold_values(moment_detail::evaluate& evaluator,Id root) {
    std::set<Id> seen;
    auto visit=[&](auto& self,Id id)->void {
        if (!seen.insert(id).second) return;
        const auto& node=evaluator.a.node(id);
        const auto& v=node.args;
        if ((node.head=="LoopB1" || node.head=="LoopB2") && v.size()==3 && v[1]==v[2]) {
            const R u=evaluator.scalar(v[1]);
            if (u>0 && evaluator.s==4*u) {
                auto& m=evaluator.pairs[{v[0],v[1],v[2]}];
                const R L=std::log(evaluator.mu2/u);
                m[1].value={.5L,0,1+L/2};
                m[2].value={1.L/3,0,5.L/9+L/3};
            }
        } else for (auto child:v) self(self,child);
    };
    visit(visit,root);
}
} // namespace

gluon_two_formula sew_gluon_two(const model& sm) {
    const auto flavors=channels(sm);
    Algebra a(&sm.algebra());
    const symbolic::inputs in(sm,a);
    const auto d=a.atom("D"),s=a.atom("LoopS"),zero=a.integer(0);
    const auto& f=sm.particle(*flavors.begin());
    const auto g=in.coupling(f,f,"G.+").first;
    const auto unit=a.mul({a.exact(mpq_class(1,16)),a.pow(g,2),a.pow(a.atom("Pi"),-2)});

    // Project the two physical gluons on the conserved-current product.
    // The two antisymmetric pairings have weight 8. The remaining
    // (D-2) terms contain X.r Y.r with r=k1-k2. The angular average
    // gives -s X.Y/(D-1). Include the Bose factor 1/2 and CA=3.
    const auto angular=a.mul({a.add({d,a.integer(-2)}),a.pow(a.add({d,a.integer(-1)}),-1)});
    const auto gauge=a.mul({unit,a.exact(mpq_class(3,2)),a.add({a.integer(-8),angular}),
                            a.call("LoopB0",{s,zero,zero})});
    // A quark cut gives 8 TR x(1-x) with TR=1/2. Keep each threshold
    // separately. The trace is per color delta with no external average.
    std::vector<Id> quarks;
    for (const auto& name:flavors) {
        const auto u=a.pow(in.mass(name),2);
        quarks.push_back(a.call("LoopB1",{s,u,u}));
        quarks.push_back(a.mul({a.integer(-1),a.call("LoopB2",{s,u,u})}));
    }
    const auto matter=a.mul({unit,a.integer(4),a.add(quarks)});
    auto save=[&](Id id){return amp_expression(a,id,{"0","0"});};
    return {save(gauge),save(matter),save(a.add({gauge,matter}))};
}

ct_value evaluate_gluon_two(const amp_expression& expr,const model& sm,R s,R mu,R alpha) {
    parameters(s,mu,alpha);
    auto p=validation::model_parameters(sm,{{"GG",std::sqrt(4*pi*alpha)}});
    p["LoopS"]=s;
    Algebra a;
    const auto root=validation_detail::import_expression(a,expr);
    moment_detail::evaluate evaluator{a,p,s,mu*mu,{},{}};
    if (s>0) threshold_values(evaluator,root);
    const auto result=evaluator.get(root);
    require(std::isfinite(std::abs(result.uv)) && std::isfinite(std::abs(result.finite)) &&
            result.ir==C{},"Expected a finite off-shell gluon coefficient with only a UV pole");
    return {{},result.uv,result.ir,result.finite};
}

gluon_two_result gluon_two(const model& sm,R s,R mu,R alpha) {
    parameters(s,mu,alpha);
    const auto flavors=channels(sm);
    const auto in=model_ew_inputs(sm);
    const vacuum_parameters v{mu,in.alpha,alpha,in.mz,in.mw};
    const auto pars=validation::model_parameters(sm);
    gluon_two_result result{};
    // Independent numerical path. The soft-subtracted splitting
    // moment is half the forward angular weight times B(1-e,1-e).
    const auto m=integrated_gluon_cut(0);
    const R norm=alpha/(2*pi);
    const C L{2*std::log(mu)-std::log(std::abs(s)),s>0?pi:0};
    result.gauge={{},norm*m.zeroth,{},norm*(m.zeroth*L+m.first)};
    for (const auto& name:flavors) {
        const C mass=pars.at(sm.particle(name).mass);
        require(mass.imag()==0 && mass.real()>0,"Expected a positive real quark mass");
        const auto x=fermion_vacuum(sm,name,mass.real(),s,v).gluon;
        result.quarks.uv+=x.pole;
        result.quarks.finite+=x.finite;
    }
    result.total=result.gauge+result.quarks;
    return result;
}

long double model_alpha_s(const model& sm) {
    const auto pars=validation::model_parameters(sm);
    for (const auto& x:sm.variables()) if (x.name=="GG") {
        const auto g=pars.at(sm.algebra().format(x.symbol));
        require(g.imag()==0,"Expected a real gluon coupling");
        require(std::isfinite(std::norm(g)),"Nonfinite gluon coupling");
        return std::norm(g)/(4*pi);
    }
    throw std::invalid_argument("Missing model input GG");
}

gluon_two_result gluon_two(const model& sm,R s) {
    return gluon_two(sm,s,model_ew_inputs(sm).mz,model_alpha_s(sm));
}
} // namespace hepcat::sm_loop
