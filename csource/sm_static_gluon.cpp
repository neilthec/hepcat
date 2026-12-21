#include "sm_static_gluon.hpp"
#include "loop_sewing.hpp"
#include "sm_fermion_symbolic.hpp"
#include "sm_gluon_coupling.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_moment_evaluator.hpp"
#include "sm_static_kernel.hpp"
#include <set>

namespace hepcat::sm_loop {
namespace {
using static_detail::check;
using R=long double;

// Project the two-gluon spin sum on the coefficient of (p.a)S, with
// p'=p+k, k^2=p.k=k.a=0. At fixed quark weight t the shifted momentum
// is r=t p-y k, 0<y<1-t. Between the two external spinors the mass
// and momentum closures of the quark yield D m S+(2-D)V(p-r).
// V(p-r)=(1-t)m S. The orbital part 2(r.a) thus contributes
//      2mt [2+(D-2)t].
// The antisymmetric part uses X adj(Y)+Y adj(X)=2 X.Y. Its two
// orders give 2[4m(1-t)-4m] = -8mt. Thus after cancelling t against
// the denominator the polynomial is -4 + 2(D-2)t, times (1-t).
// The endpoint must be continued BEFORE taking D=4. Only the constant
// term multiplies the pole. The other moments are regular at epsilon=0.
Id adjoint_moment(Algebra& a,Id m) {
    const auto pole=a.pow(a.atom("LoopEpsilon"),-1);
    const auto log=a.call("LoopPairMassLog",{m,a.integer(0)});
    const auto endpoint=a.mul({a.exact(mpq_class(-1,2)),a.add({pole,log})});
    const auto regular=[&](int j){return a.exact(mpq_class(1,j));};
    // Integral of t^(j-1-2 epsilon)(1-t), including the scale factor.
    const auto first=a.add({endpoint,a.integer(-1)});
    const auto next=a.add({regular(1),a.mul({a.integer(-1),regular(2)})});
    return a.add({a.mul({a.integer(4-8),first}),a.mul({a.integer(4),next})});
}

// A static current inserted in every colored link differentiates
// the quark two-point product. Retain its cut in the proper current.
// The on-shell field shift itself still takes the real part.
Id before_real_projection(Algebra& a,Id id) {
    const auto n=a.node(id);
    if (n.head=="LoopRealPart") return n.args.at(0);
    if (n.head!="Times" && n.head!="Plus") return id;
    auto terms=n.args;
    for (auto& x:terms) x=before_real_projection(a,x);
    return a.call(n.head,terms);
}
} // namespace

static_gluon_formula sew_static_gluon(const model& sm,const std::string& name) {
    const auto& f=sm.particle(name);
    check(!sm.is_feynman() && !sm.has_sewing_flags() && f.name==name &&
          f.spin2==1 && f.color==3 && f.mass!="0","Expected a massive elementary quark");
    Algebra a(&sm.algebra());
    const symbolic::inputs d(sm,a);
    const auto g=gluon_detail::strong_coupling(sm,a);
    const auto zero=a.integer(0),minus=a.integer(-1),half=a.exact(mpq_class(1,2));
    const auto m=d.mass(name),s=a.pow(m,2);
    const auto norm=a.mul({a.exact(mpq_class(1,16)),a.pow(a.atom("Pi"),-2)});
    const auto common=a.mul({norm,s}),strong=a.mul({norm,a.pow(g,2)});
    const auto cf=a.exact(mpq_class(4,3)),ca2=a.exact(mpq_class(3,2));
    auto expr=[&](Id x){return amp_expression(a,x,{f.mass,f.mass,"0"});};

    Id photon=zero,z=zero,h=zero,w=zero,abelian=zero,adjoint=zero;
    std::string partner;
    std::set<std::string> seen;
    loop_sewing::options opt;
    opt.proper_only=true;
    const loop_sewing::planner plan(sm);
    plan.for_each_cycle({name,f.antiname,"G.+"},[&](const loop_sewing::cycle& c) {
        check(c.corners.size()==3 && !c.closed_fermion && c.symmetry_divisor==1,
              "Expected an open three-link color product");
        const auto& first=c.corners[0].next;
        const auto& second=c.corners[1].next;
        check(c.corners[2].next==second,"Ambiguous color-current insertion");
        const auto& x=sm.particle(first);
        const auto& y=sm.particle(second);
        if (x.spin2==1) {
            check(x.name==name && y.color==8 && adjoint==zero,"Expected two adjoint links");
            adjoint=a.mul({strong,ca2,adjoint_moment(a,m)});
            return true;
        }
        check(y.spin2==1 && y.color==3 && seen.insert(x.name).second,
              "Unexpected or duplicate color-current partner");
        const auto ends=d.coupling(f,y,plan.conjugate(first));
        const auto mass2=a.pow(d.mass(x.name),2);
        const static_detail::kernel k{a,s,mass2,a.pow(d.mass(y.name),2)};
        if (x.name=="W+" || x.name=="W-") {
            check(partner.empty() && ends.first!=zero && ends.second==zero,
                  "Expected one left-handed charged transition");
            partner=y.name;
            // Only the quark partner carries color. There is no
            // insertion on the color-singlet W.
            w=a.mul({minus,common,a.pow(ends.first,2),k.charged(1,0)});
        } else {
            check(y.name==name,"Flavor change on a neutral link");
            if (mass2==zero) {
                check(x.spin2==2 && ends.first==ends.second,"Expected a vector coupling");
                if (x.color==1) photon=a.mul({a.integer(2),norm,a.pow(ends.first,2)});
                else {
                    // Sum_b T^b T^a T^b=(C_F-C_A/2)T^a. The missing
                    // C_A/2 multiplies the antisymmetric color product.
                    check(x.color==8 && ends.first==g,"Unexpected color seed");
                    abelian=a.mul({a.integer(2),strong,a.add({cf,a.mul({minus,ca2})})});
                }
            } else if (x.name=="Z") z=a.mul({common,k.neutral(ends.first,ends.second)});
            else {
                check(x.name=="h" && ends.first==ends.second,"Expected a scalar Yukawa pair");
                h=a.mul({common,k.scalar(ends.first)});
            }
        }
        return true;
    },opt);
    check(photon!=zero && z!=zero && h!=zero && w!=zero && abelian!=zero && adjoint!=zero,
          "Incomplete static color current");
    const auto total=a.add({photon,z,h,w,abelian,adjoint});

    // In a conserved color current the coupling and external background
    // normalization cancel. The two quark-line color weights sum to C_F.
    auto charge=[&](fermion_sector sector) {
        const auto p=sew_fermion(sm,name,sector);
        const Id shift=a.mul({half,a.add({validation_detail::import_expression(a,p.left_ct),
                                          validation_detail::import_expression(a,p.right_ct)})});
        return std::pair{a.mul({minus,before_real_projection(a,shift)}),shift};
    };
    const auto [ew,ew_ct]=charge(fermion_sector::electroweak);
    const auto [qcd,qcd_ct]=charge(fermion_sector::qcd);
    return {name,partner,expr(photon),expr(z),expr(h),expr(w),expr(abelian),expr(adjoint),expr(total),
            expr(ew),expr(qcd),expr(ew_ct),expr(qcd_ct),expr(a.add({ew,ew_ct,qcd,qcd_ct}))};
}

static_gluon_result evaluate_static_gluon(const static_gluon_formula& f,const model& sm,
                                         ew_inputs in,R alpha_s) {
    check(in.scale>0 && std::isfinite(in.scale) && alpha_s>=0 && std::isfinite(alpha_s),
          "Invalid scale or strong coupling");
    for (R m:in.masses) check(m>0 && std::isfinite(m),"Expected nonzero charged masses");
    validation::parameters pars;
    for (const auto& [key,x]:symbolic::bindings(sm,in,alpha_s)) pars[key]=x;
    Algebra a;
    static_detail::evaluator moments{a,pars,{}};
    moment_detail::evaluate eval{a,pars,0,in.scale*in.scale,{},{}};
    eval.tensor=[&](const std::string& name,const std::vector<R>& args) {
        check(name=="LoopPairMassLog" && args.size()==2 && args[0]>0 && args[1]==0,
              "Expected a static mass logarithm");
        return moment_detail::term{2*std::log(in.scale/args.front())};
    };
    std::set<Id> visited;
    auto prepare=[&](auto& self,Id i)->void {
        if (!visited.insert(i).second) return;
        const auto& n=a.node(i);
        if (n.head=="LoopStatic") eval.cache.emplace(i,moment_detail::term{moments.get(i)});
        else for (auto child:n.args) self(self,child);
    };
    auto get=[&](const amp_expression& x) {
        const auto root=validation_detail::import_expression(a,x);
        prepare(prepare,root);
        const auto t=eval.get(root);
        check(t.uv.imag()==0 && t.ir.imag()==0 && std::isfinite(t.uv.real()) &&
              std::isfinite(t.ir.real()) && std::isfinite(std::abs(t.finite)),
              "Nonfinite static color-current coefficient");
        return ew_term{t.uv.real(),t.ir.real(),t.finite};
    };
    return {get(f.photon),get(f.z),get(f.h),get(f.w),get(f.abelian),get(f.adjoint),get(f.total),
            get(f.vertex_ew),get(f.vertex_qcd),get(f.shift_ew),get(f.shift_qcd),get(f.charge_loop)};
}

static_gluon_result evaluate_static_gluon(const static_gluon_formula& f,const model& sm) {
    return evaluate_static_gluon(f,sm,model_ew_inputs(sm),model_alpha_s(sm));
}

static_current static_gluon_spinors(const model& sm,const static_gluon_formula& f) {
    return static_detail::project(sm,f.field,"G.+",f.charge_loop,f.total);
}
} // namespace hepcat::sm_loop
