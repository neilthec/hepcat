#include "sm_gluon_triplet.hpp"
#include "sm_gluon_coupling.hpp"
#include "sm_moment_evaluator.hpp"
#include "loop_sewing.hpp"
#include <cmath>
#include <limits>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=ct_value::number;
using gluon_detail::require;

// The like-helicity spin products on the three links reduce to the
// three barycentric coordinates. Integrate x^i y^j z^k on x+y+z=1.
mpq_class simplex(unsigned i,unsigned j,unsigned k) {
    mpq_class q(1,2);
    unsigned n=2;
    for (auto m:{i,j,k}) for (unsigned l=1;l<=m;++l)
        q*=mpq_class(l,++n);
    q.canonicalize();
    return q;
}

struct orientation {
    int first=0;
    bool equal,angle;
    explicit orientation(const std::array<int,3>& h) {
        for (int j:h) require(j==1 || j==-1,"Expected three helicity signs");
        for (;first<3 && h[first]!=h[(first+1)%3];++first) {}
        equal=h[first]==h[(first+2)%3];
        angle=h[first]<0;
    }
};
} // namespace

gluon_triplet_formula sew_gluon_triplet(const model& sm) {
    Algebra a(&sm.algebra());
    const symbolic::inputs in(sm,a);
    const auto g=gluon_detail::strong_coupling(sm,a);
    loop_sewing::options opt;
    opt.proper_only=true;
    std::map<std::string,unsigned> flavors;
    unsigned adjoint=0,contact=0;
    loop_sewing::planner(sm).for_each_cycle({"G.+","G.+","G.-"},[&](const loop_sewing::cycle& c) {
        const auto& q=sm.particle(c.corners.front().next);
        for (const auto& end:c.corners)
            require(sm.particle(end.next).name==q.name,"Mixed color loop");
        if (c.closed_fermion) {
            require(c.corners.size()==3 && q.spin2==1 && q.color==3 && q.mass!="0",
                    "Expected massive quark links");
            ++flavors[q.name];
        } else {
            require(q.spin2==2 && q.mass=="0" && q.color==8,"Unexpected gluon loop");
            if (c.corners.size()==3) ++adjoint;
            else if (c.corners.size()==2) ++contact;
            else throw std::invalid_argument("Unexpected gluon product");
        }
        return true;
    },opt);
    require(adjoint==1 && contact==3 && !flavors.empty(),"Incomplete gluon spin products");
    const auto norm=a.mul({a.exact(mpq_class(1,16)),a.pow(g,2),a.pow(a.atom("Pi"),-2)});
    const auto uv=a.atom("LoopUVPole"),ir=a.pow(a.atom("LoopEpsilon"),-1);
    const auto minus=a.integer(-1);
    const auto root=a.call("Power",{a.integer(2),a.exact(mpq_class(1,2))});
    auto expr=[&](Id x){return amp_expression(a,x,{"0","0","0"});};
    // The conserved-current Ward identity fixes the term multiplying
    // the tree by the same two-spin cut as sew_gluon_two. For SU(3),
    // CA/2[-8+(D-2)/(D-1)] at D=4, multiplying a scaleless bubble.
    const auto gauge=a.exact(mpq_class(3,2)*(mpq_class(-8)+mpq_class(2,3)));
    const auto vector=a.mul({norm,gauge,a.add({uv,a.mul({minus,ir})})});
    std::vector<Id> proper{vector},cubic;
    std::map<std::string,std::pair<amp_expression,amp_expression>> pieces;
    const auto tr=mpq_class(1,2);
    // Opposite fermion circulations subtract the two color traces.
    // With a common reference angle spinor, each translated momentum
    // insertion is proportional to one of x,y,z. Both chiralities give
    // the same product. Three factors sqrt(2) and both chiralities
    // give 4 sqrt(2). Terms with metric pairs vanish for equal helicity.
    const auto spin=a.mul({root,a.exact(4*tr*simplex(1,1,1))});
    const mpq_class weight=8*tr*mpq_class(1,6); // integral of t(1-t)
    for (const auto& [field,n]:flavors) {
        require(n==2,"Need both quark orientations");
        const auto m=in.mass(field);
        const auto kinetic=a.mul({norm,a.exact(weight),a.add({uv,a.call("LoopPairMassLog",{m,a.integer(0)})})});
        const auto equal=a.mul({g,norm,spin,a.pow(m,-2)});
        pieces.emplace(field,std::make_pair(expr(kinetic),expr(equal)));
        proper.push_back(kinetic);
        cubic.push_back(equal);
    }
    const auto p=a.add(proper);
    // Active-flavor MS subtraction. Each real residue varies by -p.
    const auto coupling=a.mul({norm,a.exact(mpq_class(1,2)),uv,
                               a.add({gauge,a.exact(weight*long(flavors.size()))})});
    const auto ct=a.add({coupling,a.mul({a.exact(mpq_class(-3,2)),p})});
    return {expr(g),expr(p),expr(ct),expr(a.add({p,ct})),expr(a.add(cubic)),std::move(pieces)};
}

gluon_triplet_result evaluate_gluon_triplet(const gluon_triplet_formula& f,const model& sm,
                                           ew_inputs in,R alpha_s) {
    require(in.scale>0 && std::isfinite(in.scale) && alpha_s>0 && std::isfinite(alpha_s),
            "Invalid strong coupling or subtraction scale");
    validation::parameters pars;
    for (const auto& [name,value]:symbolic::bindings(sm,in,alpha_s)) pars[name]=value;
    Algebra a;
    moment_detail::evaluate ev{a,pars,0,in.scale*in.scale,{},{}};
    ev.cache.emplace(a.atom("LoopUVPole"),moment_detail::term{0,1,0,0,true});
    ev.tensor=[&](const std::string& name,const std::vector<R>& args) {
        require(name=="LoopPairMassLog" && args.size()==2 && args[0]>0 && args[1]==0,
                "Expected a positive quark mass in the static logarithm");
        return moment_detail::term{2*std::log(in.scale/args[0])};
    };
    auto get=[&](const amp_expression& x) {
        const auto t=ev.get(validation_detail::import_expression(a,x));
        require(std::isfinite(std::abs(t.finite)) && std::isfinite(std::abs(t.uv)) &&
                std::isfinite(std::abs(t.ir)),"Nonfinite three-gluon projection");
        return ct_value{{},t.uv,t.ir,t.finite};
    };
    gluon_triplet_result r{get(f.strong).finite.real(),get(f.proper),get(f.shift),
                           get(f.kinetic),get(f.cubic),{}};
    for (const auto& [name,x]:f.quarks)
        r.quarks.emplace(name,std::make_pair(get(x.first),get(x.second)));
    return r;
}
gluon_triplet_result evaluate_gluon_triplet(const gluon_triplet_formula& f,const model& sm) {
    return evaluate_gluon_triplet(f,sm,model_ew_inputs(sm),model_alpha_s(sm));
}

gluon_triplet_spin gluon_triplet_spinors(const gluon_triplet_formula& f,std::array<int,3> h) {
    orientation o(h);
    Algebra a;
    auto leg=[&](int j) {
        return a.call("Spinor",{a.atom("\"Helicity\""),a.atom(o.angle?"\"Angle\"":"\"Square\""),
                                 a.integer(1+(j+o.first)%3)});
    };
    auto read=[&](const amp_expression& x){return validation_detail::import_expression(a,x);};
    auto expr=[&](Id x){return amp_expression(a,x,{"0","0","0"});};
    Id b[3];
    for (int j=0;j<3;++j) b[j]=a.call("SpinorChain",{leg(j),leg(j+1)});
    const auto zero=expr(a.integer(0));
    if (o.equal) {
        auto v=expr(a.mul({read(f.cubic),b[0],b[1],b[2]}));
        return {zero,v,zero,v};
    }
    const auto root=a.call("Power",{a.integer(2),a.exact(mpq_class(1,2))});
    const auto tree=a.mul({root,read(f.strong),a.pow(b[0],3),a.pow(a.mul({b[1],b[2]}),-1)});
    auto times=[&](const amp_expression& x){return expr(a.mul({tree,read(x)}));};
    return {expr(tree),times(f.proper),times(f.shift),times(f.kinetic)};
}

gluon_triplet_amplitude gluon_triplet_project(const gluon_triplet_result& f,std::array<int,3> h,
                                             bool angle,std::array<C,3> b) {
    orientation o(h);
    for (const auto& x:b) require(x!=C{} && std::isfinite(std::abs(x)),"Degenerate complex spinors");
    if (o.angle!=angle) return {};
    if (o.equal) {
        const auto v=ct_value(b[0]*b[1]*b[2])*f.cubic;
        return {v,{},v};
    }
    const int i=o.first;
    const ct_value t(std::sqrt(2.L)*f.strong*b[i]*b[i]*b[i]/(b[(i+1)%3]*b[(i+2)%3]));
    return {t*f.proper,t*f.shift,t+t*f.kinetic};
}
} // namespace hepcat::sm_loop
