#include "sm_static_moment.hpp"
#include "sm_static_kernel.hpp"
#include "loop_sewing.hpp"
#include "sm_fermion_symbolic.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_moment_evaluator.hpp"
#include "sm_symbolic_inputs.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R = long double;
using C = std::complex<R>;
const R pi=std::acos(-1.L);

void check(bool ok,const char* msg) {
    if (!ok) throw std::invalid_argument(msg);
}

// Polynomial in x for (t+x)^i (u-x)^j, with t+u=1.
std::array<R,4> polynomial(unsigned i,unsigned j,R t,R u) {
    std::array<R,4> c{1};
    for (unsigned n=0;n<i+j;++n) {
        const R a=n<i?t:u,b=n<i?1:-1;
        for (unsigned k=n+1;k;--k) c[k]=a*c[k]+b*c[k-1];
        c[0]*=a;
    }
    return c;
}

// b=0 with (1-t) canceled. At and above the massless-partner cut
// integrate the regular quotient and the causal logarithm separately.
C linear(unsigned i,unsigned j,R s,R a) {
    check(j>0,"Uncanceled static endpoint at t=1");
    --j;
    if (s==a) {
        check(j>0 && s>0,"Singular static moment at a massless threshold");
        return (i==0?1.L/j:1.L/2)/a; // i+j <= 2
    }
    const R t=a/s,u=(s-a)/s;
    const auto c=polynomial(i,j,t,u);
    const C L(std::log(a/(s-a)),pi);
    return (c[0]*L-c[1]-c[2]*(.5L-t))/s;
}

// For s>a+b the stationary point lies inside the interval. Center
// the polynomial there, including when the pair threshold is open.
C central(unsigned i,unsigned j,R s,R a,R b) {
    const R x=s-a-b, ab=4*a*b;
    const R lambda=std::fma(x,x,-ab)-std::fma(4*a,b,-ab);
    check(lambda!=0,"Static moment has a double root at the two-body threshold");
    const R t=(x+2*a)/(2*s), u=(x+2*b)/(2*s);
    const auto c=polynomial(i,j,t,u);
    const R r=std::sqrt(std::abs(lambda))/(2*s);
    const R d=(lambda>0?-1:1)*r*r;
    C J;
    R even=c[0]-d*c[2];
    if (lambda>0) {
        // The smaller root and the complement of the larger root
        // are computed from products, without subtracting close values.
        const R l=a/(s*(t+r)),h=b/(s*(u+r));
        J=C((std::log(l/(t+r))+std::log(h/(u+r)))/(2*r),pi/r);
        even=(polynomial(i,j,l,u+r)[0]+polynomial(i,j,t+r,h)[0])/2;
    } else {
        J=(std::atan2(t,r)+std::atan2(u,r))/r;
    }
    const R odd=c[1]-d*c[3];
    return (even*J+odd*(std::log(b)-std::log(a))/2+c[2]+c[3]*(u-t)/2)/s;
}

// In the smooth region use positive Bernstein terms and halve the panels
// near a light endpoint. This avoids the large Gram cancellations in
// elementary log formulas for very light external fermions.
R smooth_half(unsigned i,unsigned j,R s,R a,R b) {
    constexpr R x[]{.095012509837637440185L,.281603550779258913230L,
                    .458016777657227386342L,.617876244402643748447L,
                    .755404408355003033895L,.865631202387831743880L,
                    .944575023073232576078L,.989400934991649932596L};
    constexpr R w[]{.189450610455068496285L,.182603415044923588867L,
                    .169156519395002538189L,.149595988816576732081L,
                    .124628971255533872052L,.095158511682492784810L,
                    .062253523938647892863L,.027152459411754094852L};
    const R linear=a+b-s;
    if (a==0) {
        check(i && linear>0,"Singular static endpoint at t=0");
        --i;
    }
    auto value=[&](R t) {
        const R u=1-t;
        const R denominator=a==0?linear*u+b*t:a*u*u+linear*t*u+b*t*t;
        return polynomial(i,j,t,u)[0]/denominator;
    };
    const R width=a==0?linear/b:std::min(linear>0?a/linear:1,b>0?std::sqrt(a/b):1);
    R hi=.5L,total=0;
    while (hi>0) {
        const R lo=hi>width?hi/2:0,mid=(hi+lo)/2,half=(hi-lo)/2;
        for (int k=0;k<8;++k)
            total+=half*w[k]*(value(mid-half*x[k])+value(mid+half*x[k]));
        hi=lo;
    }
    return total;
}
} // namespace

C static_moment_integral(unsigned i,unsigned j,R s,R a,R b) {
    check(i<=3 && j<=3 && i+j<=3,"Static spin products require a polynomial of degree at most three");
    check(std::isfinite(s) && s>=0 && std::isfinite(a) && std::isfinite(b) &&
          a>=0 && b>=0 && (a>0 || b>0),"Invalid static moment masses");
    if (a==0) return static_moment_integral(j,i,s,b,0);
    if (b==0 && s>=a) return linear(i,j,s,a);
    const R threshold=std::sqrt(a)+std::sqrt(b);
    check(s!=threshold*threshold,"Static moment has a double root at the two-body threshold");
    if (s>a+b) return central(i,j,s,a,b);
    return smooth_half(i,j,s,a,b)+smooth_half(j,i,s,b,a);
}

namespace {

// Use p on the incoming end, q on the outgoing end and a for the photon
// dyad. Keep p != q with p^2=q^2=p.q=m^2 and a.p=a.q. Moving p right
// and q left by X adj(Y)+Y adj(X)=2 X.Y leaves an a term and a scalar
// multiplying a.p. Minus m times this scalar is the Pauli projection.
//
// For the three links k,k-p,k-q shift k=r+t(up+(1-u)q), with measure
// 2t dt du. The angular average of r X r uses r^2/D times the spin
// closure of X. Four r's give the three pairings times r^4/[D(D+2)].
// In the scalar projection the u dependence and r^4 cancel. This leaves
// P(t)+2 r^2 B(D,t)/D. With delta=(1-t)a+t b-m^2 t(1-t), the integrated
// coefficient, before multiplying by m, has numerator
//   t P(t) - H(t) delta'(t) + 2 t dB/dD delta(t),  H'=t B(4,t).
// H(0)=H(1)=0 removes the pole and converts log(delta) to delta'/delta.
// The last term is the rational remnant of the D-dimensional trace.
//
// A vector spin sum closes (q-k) a (p-k)+n^2 a, including the subtraction
// k [...] k/W, W=M_V^2. The resulting coefficients are
//   P=-2m[2(1-t)(2-t) - m^2 t^2(1-t)/W + n^2 t^2/W],
//   B=-m[(D+2)t-4]/W.
// For the two charged spin sums joined by the three-vector product,
//   P=2mt[2t+1 + m^2 t(1-t)^2/W],
//   B=m[D(t^2-2t+2)+4t^2-4t-4]/W.
// Interchange t and 1-t in the second integral *after* this reduction.
// Both then share N=2W(1-t)(2-t)-m^2 t(1-t)+n^2 t(1+t).
struct kernel {
    Algebra& a;
    Id s,w,b; // m^2, M_V^2, n^2 (or the neutral scalar squared mass in w)

    Id J(int i,int j) const {
        return a.call("LoopStatic",{a.integer(i),a.integer(j),s,w,b});
    }
    Id charged(int i,int j) const {
        const auto pair=a.add({J(i,j+1),J(i,j+2)});
        return a.add({a.mul({a.integer(2),pair}),
                      a.mul({a.integer(-1),s,a.pow(w,-1),J(i+1,j+1)}),
                      a.mul({b,a.pow(w,-1),a.add({J(i+1,j),J(i+2,j)})})});
    }
    Id neutral(Id left,Id right) const {
        // The second chiral contraction n[(q-k)a+a(p-k)] gives
        // P=2n[4(1-t)+m^2 t^3/W], B=n[(D+2)t-4]/W.
        // Set n=m after combining the two chiralities.
        const Id vector=a.add({left,right});
        const Id axial=a.add({left,a.mul({a.integer(-1),right})});
        const auto odd=a.add({a.mul({a.integer(3),J(1,1)}),J(1,2),
                              a.mul({a.integer(2),s,a.pow(w,-1),J(3,0)})});
        return a.add({a.mul({a.pow(vector,2),J(2,1)}),
                      a.mul({a.integer(-1),a.pow(axial,2),odd})});
    }
    Id scalar(Id yukawa) const {
        // Two scalar ends flip the chirality twice. The surviving
        // product has P=2mt(2-t) and B=0 for n=m.
        return a.mul({a.integer(2),a.pow(yukawa,2),a.add({J(2,0),J(2,1)})});
    }
};

struct evaluator {
    const Algebra& a;
    const validation::parameters& parameters;
    std::map<Id,C> cache;
    C get(Id id) {
        if (auto it=cache.find(id);it!=cache.end()) return it->second;
        const auto& n=a.node(id);
        C value{};
        if (n.head=="LoopStatic") {
            check(n.args.size()==5,"Malformed static moment");
            auto scalar=[&](int i) {
                const auto x=get(n.args[i]);
                check(x.imag()==0,"Complex static moment input");
                return x.real();
            };
            auto power=[&](int i) {
                const R p=scalar(i);
                check(p>=0 && p<=3 && p==std::floor(p),"Invalid static power");
                return unsigned(p);
            };
            value=static_moment_integral(power(0),power(1),scalar(2),scalar(3),scalar(4));
        } else if (n.head=="Plus") {
            for (Id k:n.args) value+=get(k);
        } else if (n.head=="Times") {
            value=1;
            for (Id k:n.args) value*=get(k);
        } else value=validation::evaluate_scalar(a,id,parameters);
        check(std::isfinite(std::abs(value)),"Nonfinite static moment");
        cache.emplace(id,value);
        return value;
    }
};
} // namespace

static_moment_formula sew_static_moment(const model& sm,const std::string& name) {
    const auto& f=sm.particle(name);
    check(f.name==name && f.spin2==1 && f.mass!="0" && (f.color==1 || f.color==3),
          "Static moment requires a massive charged fermion");
    Algebra a(&sm.algebra());
    const symbolic::inputs d(sm,a);
    const auto zero=a.integer(0),minus=a.integer(-1),half=a.exact(mpq_class(1,2));
    const auto m=d.mass(name),s=a.pow(m,2);
    const auto norm=a.mul({a.exact(mpq_class(1,16)),a.pow(a.atom("Pi"),-2)});
    const auto common=a.mul({norm,s});
    const auto q=d.coupling(f,f,"A.+").first;
    const auto weak=d.coupling(f,f,"Z");
    check(q!=zero,"Neutral fermion in charged moment");
    auto simplify=[&](Id x){return normalize_parameter_powers(a,x);};
    auto ratio=[&](Id x){return simplify(a.mul({x,a.pow(q,-1)}));};
    auto expr=[&](Id x){return amp_expression(a,x,{f.mass,f.mass,"0"});};
    auto photon=zero,gluon=zero,z=zero,h=zero,wf=zero,wv=zero;
    Id qpartner=zero,qvector=zero;
    std::string partner;
    std::set<std::string> seen;
    const loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    plan.for_each_cycle({name,f.antiname,"A.+"},[&](const loop_sewing::cycle& c) {
        check(c.corners.size()==3 && !c.closed_fermion && c.symmetry_divisor==1,
              "Expected an open three-link current");
        const auto& first=c.corners[0].next;
        const auto& second=c.corners[1].next;
        const auto& r=sm.particle(first);
        const auto& b=sm.particle(second);
        check(c.corners[2].next==second,"Mixed electromagnetic ends");
        const bool pair=r.spin2==1;
        const auto& other=pair?r:b;
        const auto& boson=pair?b:r;
        check(other.spin2==1 && boson.spin2!=1,"Wrong static current links");
        check(seen.insert(boson.name+(pair?"-pair":"-link")).second,
              "Duplicate static moment cycle");
        const auto w=a.pow(d.mass(boson.name),2);
        const auto n2=a.pow(d.mass(other.name),2);
        const kernel k{a,s,w,n2};
        if (boson.name=="W+" || boson.name=="W-") {
            check(partner.empty() || partner==other.name,"Expected a diagonal charged partner");
            partner=other.name;
            const auto g=d.coupling(f,other,pair?second:plan.conjugate(first));
            check(g.first!=zero && g.second==zero,"Expected a left charged current");
            // The spin average of the external chiralities gives gL^2/2.
            // The paired and single W products have opposite orbital signs.
            const auto weight=simplify(a.mul({common,a.pow(g.first,2)}));
            if (pair) {
                qvector=a.mul({a.integer(second=="W-"?1:-1),d.vector_triplet("A.+")});
                wv=a.mul({weight,ratio(qvector),k.charged(0,1)});
            } else {
                qpartner=d.coupling(other,other,"A.+").first;
                wf=a.mul({minus,weight,ratio(qpartner),k.charged(1,0)});
            }
        } else {
            check(!pair && other.name==name,"Unexpected neutral partner");
            auto g=d.coupling(f,f,first);
            if (w==zero) {
                // Only the metric spin closure. Its numerator reduces
                // to 4m t^2(1-t), canceling the t^2 m^2 denominator.
                check(g.first==g.second && boson.spin2==2,"Expected a vector charge");
                auto part=a.mul({a.integer(2),norm,a.pow(g.first,2)});
                if (boson.color==1) photon=part;
                else {
                    check(f.color==3 && boson.color==8,"Wrong colored emission");
                    gluon=a.mul({a.exact(mpq_class(4,3)),part});
                }
            } else if (boson.name=="Z") {
                z=a.mul({common,k.neutral(g.first,g.second)});
            } else {
                check(boson.name=="h" && g.first==g.second,"Expected a scalar Yukawa pair");
                h=a.mul({common,k.scalar(g.first)});
            }
        }
        return true;
    },opt);
    check(photon!=zero && z!=zero && h!=zero && wv!=zero &&
          (gluon!=zero)==(f.color==3),"Incomplete electromagnetic moment");
    check(simplify(a.add({ratio(qpartner),ratio(qvector),minus}))==zero,
          "Internal charges fail the electromagnetic Ward identity");
    const auto total=a.add({photon,gluon,z,h,wf,wv});

    // At the Thomson point insertion on either charged link gives the
    // derivative of the two-point product. The sum of link charges is
    // q. Project onto the real pole, before taking the spin average.
    // For an unstable top this is a charge prescription, not a width.
    const auto pencil=sew_fermion(sm,name);
    auto read=[&](const amp_expression& x){return validation_detail::import_expression(a,x);};
    auto mean=[&](Id x,Id y){return a.mul({half,a.add({x,y})});};
    const auto slope=mean(read(pencil.left_ct),read(pencil.right_ct));
    const auto v=ratio(mean(weak.first,weak.second));
    const auto tangent=simplify(a.mul({d.e,a.pow(d.gz,-1)}));
    const auto aa=a.atom("DeltaAA"),za=a.atom("DeltaZA");
    auto shift=[&](Id g){return a.mul({half,g,za});};
    const auto vertex=a.add({a.mul({minus,slope}),a.mul({minus,shift(tangent)}),
                            a.mul({minus,shift(v)})});
    const auto ct=a.add({mean(a.atom("DeltaLeft"),a.atom("DeltaRight")),
                         a.atom("DeltaEOverE"),a.mul({half,aa}),shift(v)});
    const auto de=a.add({a.mul({minus,half,aa}),shift(tangent)});
    const auto loop=a.add({vertex,slope,de,a.mul({half,aa}),shift(v)});
    check(loop==zero,"Failed symbolic Thomson cancellation");
    return {name,partner,expr(photon),expr(gluon),expr(z),expr(h),expr(wf),expr(wv),
            expr(total),expr(vertex),expr(ct),expr(loop)};
}

static_moment_result evaluate_static_moment(const static_moment_formula& formula,
                                            const model& sm,ew_inputs in,R alpha_s) {
    // A zero-mass charged particle would change the charge subtraction.
    for (R x:in.masses)
        check(x>0 && std::isfinite(x),"Thomson subtraction requires nonzero charged masses");
    validation::parameters parameters;
    for (const auto& [key,value]:symbolic::bindings(sm,in,alpha_s))
        parameters.emplace(key,value);
    Algebra a;
    evaluator eval{a,parameters,{}};
    auto get=[&](const amp_expression& x){return eval.get(validation_detail::import_expression(a,x));};
    static_moment_result out{};
    out.photon=get(formula.photon);
    out.gluon=get(formula.gluon);
    out.z=get(formula.z);
    out.h=get(formula.h);
    out.w_fermion=get(formula.w_fermion);
    out.w_vector=get(formula.w_vector);
    out.total=get(formula.total);
    const auto residue=fermion_loop(sm,in,alpha_s).on_shell(formula.field);
    const auto ew=electroweak(sm,in).on_shell();
    // Evaluate the symbolic two-point derivative from its moments and
    // compare with independent numerical field and charge subtractions.
    moment_detail::evaluate charge{a,parameters,0,in.scale*in.scale,{},{}};
    auto bind=[&](const std::string& key,const ew_term& value) {
        charge.cache.emplace(a.atom(key),moment_detail::term{value.finite,value.uv,value.ir,0,true});
    };
    bind("DeltaLeft",residue.left);
    bind("DeltaRight",residue.right);
    bind("DeltaAA",ew.aa);
    bind("DeltaZA",ew.za);
    bind("DeltaEOverE",ew.charge);
    auto term=[&](const amp_expression& x){return charge.get(validation_detail::import_expression(a,x));};
    const auto vertex=term(formula.charge_vertex);
    const auto ct=term(formula.charge_counterterm);
    const auto combined=moment_detail::sum(vertex,ct);
    out.charge_vertex=vertex.finite;
    out.charge_counterterm=ct.finite;
    out.charge_loop=combined.finite;
    check(std::abs(combined.uv)<1.e-10L && std::abs(combined.ir)<1.e-10L &&
          std::abs(combined.finite)<1.e-10L,"Thomson cancellation failed");
    return out;
}

static_moment_result evaluate_static_moment(const static_moment_formula& f,const model& sm) {
    return evaluate_static_moment(f,sm,model_ew_inputs(sm),model_alpha_s(sm));
}

} // namespace hepcat::sm_loop
