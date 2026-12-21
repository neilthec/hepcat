#include "sm_current_reduction.hpp"
#include "sm_massive_current.hpp"
#include "sm_triangle.hpp"
#include "sm_four_integral.hpp"
#include "sm_four_fermion.hpp"
#include <set>
#include "sm_charged_photon.hpp"
#include "sm_ew_current.hpp"
#include "sm_neutral_exchange.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_weak_sewing.hpp"
#include "sm_current.hpp"
#include "loop_sewing.hpp"
#include "loop_integral.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
using V=ct_value;
const R pi=std::acos(-1.L);
void check(bool b,const std::string& text) { if (!b) throw std::invalid_argument(text); }

using namespace current_reduction;
const auto kp=(k2-m1-poly::atom(1))/2,kq=(k2-m2-poly::atom(2))/2;
// Keep one contraction orthogonal to both null endpoints intact. The
// coefficient of its spinor insertion is the metric moment itself.
// Projecting through k_perp^2 instead would introduce a false 1/s.
const auto transverse=poly::atom(13);
basis reduce_null(const poly& terms) {
    poly scalar;
    basis moments;
    for (const auto& [powers,weight]:terms.terms) {
        auto e=powers;
        if (!e[13]) {
            scalar.add(e,weight);
            continue;
        }
        if (e[13]!=1 || e[0]>1 || e[1] || e[2])
            throw std::logic_error("Unexpected pinch in null metric moment");
        auto& c=moments[e[0]?20:19]; // B00 from pinching the common link, or C00
        e[13]=e[0]=0;
        c.add(e,weight);
    }
    auto result=reduce(scalar);
    for (int i:{19,20}) result[i]=result[i]+moments[i];
    return result;
}

// q is the outgoing fermion, p the incoming one. The transverse
// insertion a is orthogonal to both. Project onto the tree spinor
// between the same external ends. When a is outside the word its
// contraction with k is implicit: <q|k|p] (k,a) gives k_T^2/(D-2).
poly dot(char i,char j) {
    if (j<i) std::swap(i,j);
    if (i=='a') {
        check(j!='a',"Two external current insertions");
        return j=='k'?1:0;
    }
    if (i==j) return i=='k'?k2:0;
    if (i=='k') return j=='p'?kp:kq;
    return (0-s)/2;
}
poly project(std::string w) {
    if (w.front()=='q' || w.back()=='p') return 0;
    if (w.size()==1) return w[0]=='a'?1:transverse;
    // Move q to the left and p to the right. The remaining letters
    // are ordered a,k. The anticommuting term shortens by two.
    auto rank=[](char c){return c=='q'?0:c=='a'?1:c=='k'?2:3;};
    for (unsigned i=1;i<w.size();++i) {
        const char x=w[i-1],y=w[i];
        if (rank(x)<rank(y)) continue;
        auto v=w;
        v.erase(i-1,2);
        auto contraction=dot(x,y)*project(v);
        if (x==y) return contraction;
        std::swap(w[i-1],w[i]);
        return 2*contraction-project(w);
    }
    throw std::logic_error("Unreduced chiral word");
}
poly close(std::string w,std::string prefix={}) {
    if (w.empty()) return D*project(prefix);
    const auto tail=w.substr(1);
    return 2*project(prefix+tail+w[0])-close(tail,prefix+w[0]);
}
struct vec {
    std::map<char,poly> sum;
    vec()=default;
    vec(char i) { sum.emplace(i,1); }
    friend vec operator+(vec a,const vec& b) {
        for (const auto& [i,x]:b.sum) a.sum[i]=a.sum[i]+x;
        return a;
    }
    friend vec operator*(const poly& c,vec a) {
        for (auto& [i,x]:a.sum) x=c*x;
        return a;
    }
    friend vec operator-(vec a,const vec& b) {return a+(-1)*b;}
};
poly inner(const vec& a,const vec& b) {
    poly p;
    for (auto& [i,x]:a.sum) for (auto& [j,y]:b.sum) p=p+x*y*dot(i,j);
    return p;
}
poly chain(const vec& a,const vec& b,const vec& c) {
    poly p;
    for (auto& [i,x]:a.sum) for (auto& [j,y]:b.sum) for (auto& [l,z]:c.sum)
        p=p+x*y*z*project(std::string{i,j,l});
    return p;
}

// The mass part of an internal spin-one sum subtracts its longitudinal
// product. Retain the determinants before any denominator is canceled.
poly through_fermion(bool flipped,bool massless=false) {
    auto link=[&](std::string w) {
        if (massless) return close(w);
        return close(w)-poly::atom(3,-1)*project("k"+w+"k");
    };
    if (flipped) return m1*link("a");
    return link("qap")-link("qak")-link("kap")+link("kak");
}
poly through_vectors(bool massless=false) {
    const vec k('k'),p('p'),q('q'),a('a');
    const vec x=q-k,y=k-p,z=p-q;
    const auto invx=poly::atom(8,-1),invy=massless?poly(0):poly::atom(4,-1);
    auto spin=[](const vec& r,const vec& v,const poly& inv){return v-inv*inner(r,v)*r;};
    const auto trace=close("k")-invx*chain(x,k,x)-invy*chain(y,k,y)
                     +invx*invy*inner(x,y)*chain(x,k,y);
    return inner(x-y,a)*trace+chain(spin(x,y-z,invx),k,spin(y,a,invy))
                            +chain(spin(x,a,invx),k,spin(y,z-x,invy));
}

} // namespace

neutral_formula sew_neutral_current(const model& sm,const std::string& field) {
    return sew_neutral_exchange(sm,field,"Z");
}

neutral_formula sew_neutral_exchange(const model& sm,const std::string& field,
                                     const std::string& current) {
    const bool photon=current=="A.+";
    check(photon || current=="Z","Use Z or A.+ for the neutral current");
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    const auto& f=sm.particle(field);
    check(f.spin2==1 && f.name==field,"Supply the fermion, not its conjugate");
    const std::vector<std::string> legs{field,f.antiname,current};
    const auto zero=a.integer(0),inv=a.atom("LoopS"),half=a.exact(mpq_class(1,2));
    auto sq=[&](Id x){return a.pow(x,2);};
    const auto z=d.coupling(f,f,"Z");
    const std::vector<std::string> emission{field,f.antiname,"A.+"};
    Id charge=zero;
    for (const auto& row:sm.vertices())
        if (row.legs==emission) charge=d.coupling(f,f,"A.+").first;
    // A neutrino has no photon tree. The charged partner and W pair
    // still give both proper products and the Z admixture survives.
    const std::array<Id,2> weak{z.first,z.second},em{charge,charge};
    const auto& tree=photon?em:weak;
    const auto& mixed=photon?weak:em;
    std::array<Id,2> vertex{zero,zero};
    unsigned nf=0,nv=0;
    loop_sewing::planner plan(sm);
    loop_sewing::options options;
    options.proper_only=true;
    static const auto conserving=reduce_null(through_fermion(false));
    static const auto reversed=reduce_null(through_fermion(true));
    static const auto vectors=reduce_null(through_vectors());
    plan.for_each_cycle(legs,[&](const auto& cycle){
        check(cycle.corners.size()==3,"Unexpected neutral cycle");
        const auto& first=cycle.corners[0].next;
        const auto& second=cycle.corners[1].next;
        const auto& r=sm.particle(first);
        const auto& t=sm.particle(second);
        if (!r.spin2 || !t.spin2 || !sm.particle(cycle.corners[2].next).spin2)
            return true; // A scalar at a massless external end has zero Yukawa coupling.
        // The diagonal photon is evaluated separately. A gluon
        // between these two ends belongs to a different coupling order.
        if (r.mass=="0" && r.spin2==2) return true;
        check(second==cycle.corners[2].next,"Unexpected mixed neutral pair");
        bool ff=r.spin2==2;
        const auto& partner=ff?t:r;
        const auto& boson=ff?r:t;
        check(partner.spin2==1 && boson.spin2==2 && boson.mass!="0","Expected a massive link");
        const auto b=sq(d.mass(boson.name));
        const auto m=partner.name==field?zero:sq(d.mass(partner.name));
        const auto g=d.coupling(f,partner,ff?plan.conjugate(first):second);
        const auto center=ff?d.coupling(partner,partner,current):std::pair{zero,zero};
        Id normal,flip=zero;
        if (ff) {
            ++nf;
            normal=insert(a,conserving,b,m,m,inv);
            if (m!=zero) flip=insert(a,reversed,b,m,m,inv);
        } else {
            ++nv;
            check(second=="W-" || second=="W+","Expected charged vector pair");
            normal=a.mul({photon?d.e:d.gz,a.integer(second=="W-"?1:-1),insert(a,vectors,m,b,b,inv)});
        }
        for (int j=0;j<2;++j) {
            const auto term=ff?a.add({a.mul({j?center.second:center.first,normal}),
                                      a.mul({j?center.first:center.second,flip})}):normal;
            vertex[j]=a.add({vertex[j],a.mul({sq(j?g.second:g.first),term})});
        }
        return true;
    },options);
    check(nf && nv,"Incomplete neutral-current model");
    const auto norm=a.mul({a.exact(mpq_class(1,16)),a.pow(a.atom("Pi"),-2)});
    auto expr=[&](Id i){return amp_expression(a,i,{"0","0",sm.particle(current).mass});};
    const auto projected=current_projection();
    const auto L=a.atom("LoopTimelikeLog");
    auto end=[&](unsigned j) {
        auto born=expr(tree[j]);
        auto var=symbolic_parameter_variation(sm,legs,born);
        const auto ct=a.add({validation_detail::import_expression(a,var),
            a.mul({tree[j],a.add({a.atom(j?"DeltaRight":"DeltaLeft"),
                                 a.mul({half,a.atom(photon?"DeltaAA":"DeltaZZ")})})}),
            a.mul({half,mixed[j],a.atom(photon?"DeltaZA":"DeltaAZ")})});
        const auto q=a.mul({norm,sq(charge),tree[j]});
        auto dbl=a.integer(long(projected.double_pole)),single=a.integer(long(projected.single_pole));
        const auto finite=a.integer(long(projected.finite));
        return neutral_end{born,expr(a.mul({norm,vertex[j]})),expr(ct),
            expr(a.mul({q,dbl})),expr(a.mul({q,a.add({single,a.mul({L,dbl})})})),
            expr(a.mul({q,a.add({finite,a.mul({L,single}),a.mul({half,sq(L),dbl})})}))};
    };
    return {field,end(0),end(1),nf,nv,current};
}

charged_formula sew_charged_current(const model& sm,const std::string& field,
                                    const std::string& partner,const std::string& boson) {
    return sew_charged_exchange(sm,field,partner,boson);
}

charged_formula sew_charged_exchange(const model& sm,const std::string& field,
                                     const std::string& partner,const std::string& boson) {
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    const auto& f=sm.particle(field);
    const auto& g=sm.particle(partner);
    check(f.name==field && g.name==partner && (boson=="W+" || boson=="W-"),
          "Use two particle names and the incoming charged vector");
    const std::vector<std::string> legs{field,g.antiname,boson};
    const auto zero=a.integer(0),inv=a.atom("LoopS");
    const auto weak=d.coupling(f,g,boson);
    check(weak.second==zero,"Expected a left charged current");
    const auto tree=weak.first;
    const auto norm=a.mul({a.exact(mpq_class(1,16)),a.pow(a.atom("Pi"),-2)});
    const auto z=a.pow(d.mass("Z"),2),w=a.pow(d.mass(boson),2);
    Id vertex=zero;
    unsigned nf=0,nv=0;
    loop_sewing::planner plan(sm);
    loop_sewing::options options;
    options.proper_only=true;
    static const auto ff=reduce_null(through_fermion(false)),aa=reduce_null(through_fermion(false,true));
    static const auto vv=reduce_null(through_vectors()),va=reduce_null(through_vectors(true));
    plan.for_each_cycle(legs,[&](const auto& cycle){
        check(cycle.corners.size()==3,"Unexpected charged cycle");
        const auto& first=cycle.corners[0].next;
        const auto& second=cycle.corners[1].next;
        const auto& third=cycle.corners[2].next;
        if (first=="h" || second=="h" || third=="h") return true;
        if (sm.particle(first).spin2==2) {
            if (sm.particle(first).color!=1) return true;
            check(first=="A.+" || first=="Z","Unsupported neutral link");
            ++nf;
            const bool photon=first=="A.+";
            const auto h=insert(a,photon?aa:ff,photon?zero:z,zero,zero,inv);
            vertex=a.add({vertex,a.mul({h,d.coupling(f,f,first).first,d.coupling(g,g,first).first})});
        } else {
            const bool at_f=first==field;
            const auto& neutral=at_f?third:second;
            check((at_f || first==partner) && (neutral=="A.+" || neutral=="Z"),
                  "Unexpected vector current");
            ++nv;
            const auto& leg=at_f?f:g;
            const bool photon=neutral=="A.+";
            // Exchange both null ends to put the massive W on link 2.
            const auto h=insert(a,photon?va:vv,zero,photon?zero:z,w,inv);
            vertex=a.add({vertex,a.mul({h,d.coupling(leg,leg,neutral).first,photon?d.e:d.gz,
                                          a.integer((boson=="W-")==at_f?1:-1)})});
        }
        return true;
    },options);
    check(nf && nv,"Incomplete charged-current model");
    auto expr=[&](Id x){return amp_expression(a,x,{"0","0",sm.particle(boson).mass});};
    auto born=expr(tree);
    auto var=symbolic_parameter_variation(sm,legs,born);
    const auto ct=a.add({validation_detail::import_expression(a,var),
        a.mul({tree,a.exact(mpq_class(1,2)),a.add({a.atom("DeltaLeft"),a.atom("DeltaPartnerLeft"),
                                                   a.atom("DeltaWW")})})});
    return {field,partner,boson,born,expr(a.mul({tree,norm,vertex})),expr(ct),nf,nv};
}

namespace {
// Integrate the second simplex parameter analytically. Split on the
// physical cut before quadrature, retaining the timelike boundary value.
C triangle(R t,R a,R b,R c) {
    check(a>=0 && b>=0 && b==c && a+b>0 && (t!=0 || b>0),"Unsupported neutral triangle");
    // At t=0 the simplex reduces to -integral (1-x)/(b+(a-b)x) dx.
    // The quadrature below already has its smooth a=b limit. Remove the
    // integrable logarithmic endpoint as well when the first mass vanishes.
    if (t==0 && a==0) return -1/b;
    std::vector<R> edge{0,1};
    if (b==c && b>0 && t>=4*b) {
        const auto x=2*b/t/(1+std::sqrt(1-4*b/t));
        edge={0,x,1-x,1};
    }
    static const auto rule=loop_sewing::integral::unit_rule(96);
    C value{};
    for (unsigned j=1;j<edge.size();++j) {
        const R lo=edge[j-1],hi=edge[j];
        if (lo==hi) continue;
        for (auto [u,w]:rule) {
            const R v=1-u,U=u*u*u*u,V=v*v*v*v;
            const R x=(lo*V+hi*U)/(U+V),y=((1-lo)*V+(1-hi)*U)/(U+V);
            const R jac=4*(hi-lo)*U*V/((U+V)*(U+V)*u*v);
            const R den=a-c+t*x;
            const R start=y*a+x*b;
            const R end=y*c+x*b-t*x*y;
            const R delta=-y*den/start;
            C kernel;
            if (std::abs(delta)<.1L)
                kernel=den==0?-y/start:std::log1p(delta)/den;
            else {
                // At a threshold an endpoint can round onto a root.
                R ratio=end/start;
                if (edge.size()==4) {
                    auto from=[&](R r){return ((lo-r)*V+(hi-r)*U)/(U+V);};
                    ratio=t*from(edge[1])*from(edge[2])/start;
                }
                kernel=C(std::log(std::abs(ratio)),ratio<0?-pi:0)/den;
            }
            value+=w*jac*kernel;
        }
    }
    return value;
}

// Real part of Li2 on the real axis. Reduce to a convergent power
// series on [0,1/2]. The +i0 discontinuity is added in the triangle.
R real_dilog(R x) {
    if (x==1) return pi*pi/6;
    if (x<-1) {
        const R l=std::log(-x);
        return -pi*pi/6-l*l/2-real_dilog(1/x);
    }
    if (x<0) {
        const R l=std::log1p(-x);
        return -l*l/2-real_dilog(x/(x-1));
    }
    if (x>.5L) return pi*pi/6-std::log(x)*std::log(std::abs(1-x))-real_dilog(1-x);
    R sum=0,power=x;
    for (int n=1;n<=80;++n) {
        const R next=sum+power/(n*n);
        if (next==sum) break;
        sum=next;
        power*=x;
    }
    return sum;
}

// A scalar coefficient at order zero can carry two powers of epsilon.
// Its product with a UV pole contributes to the finite answer.
struct term {
    V value;
    C eps{},eps2{},pole2{};
};
struct evaluator {
    Algebra a;
    R invariant,mu2;
    const sm_counterterms& ct;
    const ew_constants& ew;
    const fermion_constants& f;
    const fermion_constants* partner=nullptr;
    std::map<std::string,ew_term> charged_fields;
    const electroweak* self=nullptr;
    R transfer=0;
    std::map<Id,term> values;
    std::map<std::array<Id,3>,std::array<ew_function,4>> pairs;
    std::map<std::array<R,6>,std::array<triangle_moments,2>> current_moments;
    evaluator(R s,R scale,const sm_counterterms& c,const ew_constants& e,const fermion_constants& ferm)
        : invariant(s),mu2(scale*scale),ct(c),ew(e),f(ferm) {}
    V operator()(const amp_expression& expression) {
        return get(validation_detail::import_expression(a,expression)).value;
    }
    term get(Id id) {
        auto old=values.find(id);
        if (old!=values.end()) return old->second;
        return values.emplace(id,visit(id)).first->second;
    }
    term visit(Id id) {
        const auto& n=a.node(id);
        const auto& h=n.head;
        const auto& v=n.args;
        auto scalar=[&](int i){return get(v.at(i)).value.tree.real();};
        if (h=="LoopT") return {transfer};
        if (h=="LoopCrossedLog") return {C(std::log(mu2/std::abs(transfer)),transfer>0?pi:0)};
        if (auto it=charged_fields.find(h);it!=charged_fields.end()) return {V::variation(it->second)};
        if (self && (h=="LoopRenZZ" || h=="LoopRenAA" || h=="LoopRenAZ" || h=="LoopRenWW")) {
            const auto kind=h=="LoopRenZZ"?ew_channel::zz:h=="LoopRenAA"?ew_channel::aa:
                            h=="LoopRenWW"?ew_channel::ww:ew_channel::az;
            return {V::variation(self->renormalized(kind,scalar(0)).value)};
        }
        if (h=="LoopMixedD") {
            check(v.size()==5,"Malformed mixed box");
            const auto k=null_mixed_box(scalar(0),scalar(1),scalar(2),scalar(3),scalar(4),std::sqrt(mu2));
            return {V{{},{},k[1],k[2]},{},{},k[0]};
        }
        if (h=="LoopD0") {
            check(v.size()==10 && scalar(0)==0 && scalar(1)==0 && scalar(2)==0 &&
                  scalar(3)==0 && scalar(7)==0,"Expected massless external legs and first internal fermion");
            const auto s=scalar(4),t=scalar(5),u=scalar(6),w=scalar(8),b=scalar(9);
            if (u==0 || w==0) {
                check(b==0,"Massive fermion at a singular vector end");
                const auto k=soft_massless_box(s,t,u+w,std::sqrt(mu2));
                return {V{{},{},k[1],k[2]},{},{},k[0]};
            }
            return {V{{},{},{},finite_massless_box(s,t,u,w,b)}};
        }
        if (h=="LoopC00") {
            check(v.size()==6 && scalar(0)==0 && scalar(2)==0,"Expected two null triangle ends");
            return {V{{},.25L,{},null_triangle_metric(scalar(1),scalar(3),scalar(4),scalar(5),std::sqrt(mu2))}};
        }
        if (h=="LoopB00") {
            const auto z=sewing_detail::bubble_moments(scalar(1),scalar(2),scalar(0),mu2);
            return {V::variation(z[3].value)/2};
        }
        if (h=="LoopS") return {invariant};
        if (h=="LoopTimelikeLog") return {C(std::log(mu2/std::abs(invariant)),invariant>0?pi:0)};
        if (h=="Pi") return {pi};
        if (h=="D") return {4.L,-2.L};
        if (h=="DeltaLeft") return {V::variation(f.left)};
        if (h=="DeltaRight") return {V::variation(f.right)};
        if (h=="DeltaPartnerLeft" && partner) return {V::variation(partner->left)};
        if (h=="DeltaPartnerRight" && partner) return {V::variation(partner->right)};
        if (h=="DeltaHH") return {V::variation(ew.hh)};
        if (h=="DeltaWW") return {V::variation(ew.ww)};
        if (h=="DeltaZZ") return {V::variation(ew.zz)};
        if (h=="DeltaAZ") return {V::variation(ew.az)};
        if (h=="DeltaZA") return {V::variation(ew.za)};
        if (h=="DeltaAA") return {V::variation(ew.aa)};
        if (h=="ModelParameter") {
            const auto& label=a.node(v.at(0)).head;
            const auto name=label.substr(1,label.size()-2);
            if (name.rfind("Delta",0)!=0) return {ct.parameter(a.format(id)).tree};
            auto x=ct.parameter(name.substr(5));
            x.tree=0;
            return {x};
        }
        mpq_class q;
        if (a.number(id,q)) return {R(q.get_num().get_d())/q.get_den().get_d()};
        if (h=="Power") {
            const auto x=get(v[0]); const auto r=scalar(1);
            if (r!=std::floor(r)) {
                check(x.value.tree.imag()==0 && x.value.tree.real()>0 && x.eps==C{},"Non-scalar root");
                return {std::pow(x.value.tree.real(),r)};
            }
            const auto val=ct_power(x.value,int(r));
            if (x.eps==C{} && x.eps2==C{}) return {val};
            const C first=x.eps/x.value.tree;
            return {val,r*first*val.tree,r*(x.eps2/x.value.tree+(r-1)*first*first/2.L)*val.tree};
        }
        if (h=="Plus" || h=="Times") {
            term t{h=="Plus"?0.L:1.L};
            for (auto child:v) {
                const auto x=get(child);
                if (h=="Plus") t={t.value+x.value,t.eps+x.eps,t.eps2+x.eps2,t.pole2+x.pole2};
                else {
                    auto y=t.value*x.value;
                    y.finite+=x.eps*(t.value.uv+t.value.ir)+t.eps*(x.value.uv+x.value.ir)
                             +x.eps2*t.pole2+t.eps2*x.pole2;
                    y.ir+=x.eps*t.pole2+t.eps*x.pole2;
                    t={y,t.eps*x.value.tree+t.value.tree*x.eps,
                       t.eps2*x.value.tree+t.value.tree*x.eps2+t.eps*x.eps,
                       t.pole2*x.value.tree+t.value.tree*x.pole2};
                }
            }
            return t;
        }
        if (h=="LoopTadpole") {
            const R u=scalar(0);
            return {V{{},u,{},u?u*(1+std::log(mu2/u)):0}};
        }
        if (h=="LoopPairC") {
            check(v.size()==8,"Malformed current triangle");
            const R i=scalar(0),j=scalar(1);
            check((i==1 || i==2) && (j==0 || j==2 || (i==1 && j==1)),
                  "Malformed current triangle moment");
            const R p=scalar(2),t=scalar(3),q=scalar(4),u=scalar(5),b=scalar(6),c=scalar(7);
            const std::array<R,6> key{p,t,q,u,b,c};
            auto it=current_moments.find(key);
            if (it==current_moments.end()) {
                std::array<triangle_moments,2> value{};
                if ((u==0 && b==p && c==q) || (b==0 && u==p && c==t) || (c==0 && u==q && b==t))
                    value=soft_triangle_moments(p,t,q,u,b,c,std::sqrt(mu2));
                else value[1]=finite_triangle_moments(p,t,q,u,b,c);
                it=current_moments.emplace(key,value).first;
            }
            const int index=j?int(1+i+j):int(i);
            const R sign=j?1:-1;
            return {V{{},{},sign*it->second[0][index],sign*it->second[1][index]}};
        }
        if (h=="LoopC0") {
            check(v.size()==6,"Malformed triangle");
            const R p=scalar(0),t=scalar(1),q=scalar(2),u=scalar(3),b=scalar(4),c=scalar(5);
            if (p!=0 || q!=0) {
                auto soft=[&](R x,R y,R z){
                    const auto coeff=soft_current_triangle(x,y,z,std::sqrt(mu2));
                    return term{V{{},{},coeff[0],coeff[1]}};
                };
                if (u==0 && b==p && c==q) return soft(b,c,t);
                if (b==0 && u==p && c==t) return soft(u,c,q);
                if (c==0 && u==q && b==t) return soft(u,b,p);
                return {V{{},{},{},finite_triangle(p,t,q,u,b,c)}};
            }
            // Remove (4 pi)^eps / Gamma(1-eps). For a massless
            // photon and fermion opposite a W, Delta=y*(w-t*x).
            // Integrating y gives an IR pole. A second pole occurs
            // only on the W shell or if all three lines are massless.
            if (u==0 && (b==0 || c==0)) {
                const R w=b+c;
                check(w>=0 && (w!=0 || t!=0),"Singular charged triangle");
                if (std::abs(t)<w/8) {
                    // Divide out r before evaluating the two series. The
                    // constant terms are both 1, including at zero transfer.
                    const R r=t/w;
                    R log_ratio=1,dilog_ratio=1,power=r;
                    for (int n=2;n<=32;++n) {
                        const R next=log_ratio+power/n;
                        if (next==log_ratio) break;
                        log_ratio=next;
                        dilog_ratio+=power/(n*n);
                        power*=r;
                    }
                    const R finite=dilog_ratio+log_ratio*(r*log_ratio+std::log(mu2/w));
                    return {V{{},{},log_ratio/w,finite/w}};
                }
                if (w==0 || w==t) {
                    const R coeff=w==0?1/t:-.5L/t;
                    const C L(std::log(mu2/std::abs(t)),w==0 && t>0?pi:0);
                    return {V{{},{},coeff*L,coeff*(L*L/2.L+(w==0?0.L:pi*pi/6))},{},{},coeff};
                }
                const R r=t/w;
                const C l(r<.5L?std::log1p(-r):std::log(std::abs((w-t)/w)),t>w?-pi:0);
                const C li(real_dilog(r),t>w?pi*std::log(r):0);
                return {V{{},{},-l/t,(li+l*(l-std::log(mu2/w)))/t}};
            }
            if (b!=c) return {V{{},{},{},finite_triangle(0,t,0,u,b,c)}};
            return {V{{},{},{},triangle(t,u,b,c)}};
        }
        if (h=="LoopB0" || h=="LoopB1" || h=="LoopB2") {
            if (scalar(0)==0 && scalar(1)==0 && scalar(2)==0) {
                const R pole=1.L/(1+h[5]-'0');
                return {V{{},pole,-pole,{}}};
            }
            auto [p,fresh]=pairs.try_emplace(std::array<Id,3>{v[0],v[1],v[2]});
            if (fresh) p->second=sewing_detail::bubble_moments(scalar(1),scalar(2),scalar(0),mu2);
            return {V::variation(p->second[h[5]-'0'].value)};
        }
        throw std::invalid_argument("Unknown neutral current input "+a.format(id));
    }
};
} // namespace

radiative_formula sew_radiative_current(const model& sm,const std::string& field,
                                       const std::string& partner,const std::string& boson) {
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    const auto& f=sm.particle(field);
    const auto& g=sm.particle(partner);
    check(f.name==field && g.name==partner && (boson=="Z" || boson=="W+" || boson=="W-"),
          "Specify the two particle names and the incoming vector");
    const auto weak=d.coupling(f,g,boson);
    const auto zero=a.integer(0);
    auto charge=[&](const model_particle& leg){
        const std::vector<std::string> ends{leg.name,leg.antiname,"A.+"};
        for (const auto& row:sm.vertices())
            if (row.legs==ends) return d.coupling(leg,leg,"A.+").first;
        return zero;
    };
    // Charge on the fermion line, including e, before conjugating leg 2.
    const auto q=charge(f),r=charge(g);
    const auto s=a.atom("LoopS"),x=a.atom("s13"),y=a.atom("s23");
    auto sq=[&](Id i){return a.pow(i,2);};
    auto sub=[&](Id i,Id j){return a.add({i,a.mul({a.integer(-1),j})});};
    const auto weight=a.mul({a.exact(mpq_class(2*std::abs(f.color),3)),
                             a.add({sq(weak.first),sq(weak.second)})});
    // Sewing the vector emission subtracts the parent's share of
    // each daughter end. Combine BEFORE squaring to keep the zero.
    const auto effective=q==r?q:a.mul({a.add({a.mul({q,y}),a.mul({r,x})}),a.pow(a.add({x,y}),-1)});
    const auto square=a.mul({a.integer(2),weight,sq(effective),a.pow(x,-1),a.pow(y,-1),
                             a.add({sq(sub(s,x)),sq(sub(s,y))})});
    const auto total=a.add({sq(q),sq(r)}),parent=sq(sub(q,r));
    const auto scale=a.call("Log",{a.mul({a.atom("mu2"),a.pow(s,-1)})});
    const auto pi2=sq(a.atom("Pi"));
    const auto normalization=a.mul({s,weight,a.exact(mpq_class(1,8)),a.pow(pi2,-1)});
    // Put t=x/(x+y). After symmetrizing, the charge weight is
    // (q^2+r^2)/2 - (q-r)^2 t(1-t). Only the first moment has a
    // collinear pole. In the second, the soft beta integral gives
    // -1/eps-4 and the finite angular integral supplies 1/3.
    const auto single=a.add({a.mul({a.exact(mpq_class(3,2)),total}),parent});
    const auto finite=a.add({a.mul({total,sub(a.exact(mpq_class(19,4)),
                                              a.mul({a.exact(mpq_class(1,2)),pi2}))}),
                             a.mul({a.exact(mpq_class(11,3)),parent})});
    const auto mass=sm.particle(boson).mass;
    auto expr=[&](Id x){return amp_expression(a,a.mul({normalization,x}),{"0","0",mass});};
    return {field,partner,boson,amp_expression(a,square,{"0","0","0",mass}),
            expr(total),expr(a.add({single,a.mul({scale,total})})),
            expr(a.add({finite,a.mul({scale,single}),a.mul({a.exact(mpq_class(1,2)),sq(scale),total})}))};
}

namespace {
struct radiation_inputs {
    Algebra a;
    validation::parameters values;
    R s;
    radiation_inputs(const radiative_formula& f,const model& sm,ew_inputs in) {
        for (const auto& [name,x]:symbolic::bindings(sm,in)) values[name]=x;
        auto massive=[&](const std::string& name) {
            const auto& m=sm.particle(name).mass;
            return m!="0" && values.at(m)!=C{};
        };
        check(!massive(f.field) && !massive(f.partner),"Photon emission requires massless daughters");
        const auto mass=f.boson=="Z"?in.mz:in.mw;
        s=mass*mass;
        values["LoopS"]=s;
        values["mu2"]=in.scale*in.scale;
    }
    R operator()(const amp_expression& expr) {
        auto id=validation_detail::import_expression(a,expr);
        return validation::evaluate_scalar(a,id,values).real();
    }
};
} // namespace

R radiative_square(const radiative_formula& f,const model& sm,ew_inputs in,R x,R y) {
    radiation_inputs inputs(f,sm,in);
    check(x>0 && y>0 && x+y<=inputs.s,"Expected a physical photon point away from collinear ends");
    inputs.values["s13"]=x;
    inputs.values["s23"]=y;
    return inputs(f.square);
}

integrated_photon integrate_photon(const radiative_formula& f,const model& sm,ew_inputs in) {
    radiation_inputs inputs(f,sm,in);
    return {inputs(f.double_pole),inputs(f.single_pole),inputs(f.finite)};
}

four_fermion_result evaluate_four_fermion(const four_fermion_formula& formula,const model& sm,
                                         R s,R t,ew_inputs in) {
    const R u=-s-t;
    check(std::isfinite(s) && std::isfinite(t) && std::isfinite(u) &&
          s!=0 && t!=0 && u!=0 && (int(s>0)+int(t>0)+int(u>0)==1),
          "Require a physical noncollinear massless scattering point");
    if (formula.first==formula.first_out) {
        check(s!=in.mz*in.mz && (formula.first!=formula.second || t!=in.mz*in.mz),
              "Zero-width neutral resonance");
        check(!formula.crossed_charged || t!=in.mw*in.mw,"Zero-width crossed charged resonance");
    } else check(s!=in.mw*in.mw,"Zero-width charged resonance");
    const electroweak pairs(sm,in);
    const auto ew=pairs.on_shell();
    const fermion_loop matter(sm,in);
    sm_counterterms::matter shifts;
    for (const auto& p:sm.particles()) if (p.spin2==1)
        shifts[p.name]=matter.on_shell(p.name,fermion_sector::weak);
    const sm_counterterms ct(sm,in,ew,model_alpha_s(sm),{},shifts);
    const auto& f=formula.first;
    const auto& g=formula.second;
    for (const auto& name:formula.light)
        check(ct.mass(name).tree==C{},"The external fields and first internal lepton must be massless");
    evaluator eval(s,in.scale,ct,ew,shifts.at(f));
    eval.partner=&shifts.at(g);
    eval.transfer=t;
    eval.self=&pairs;
    auto field=[&](const std::string& name) {
        return matter.on_shell(name,fermion_sector::electroweak).left;
    };
    const bool crossed=f==formula.first_out;
    eval.charged_fields={{"FirstDeltaLeft",field(f)},{"SecondDeltaLeft",field(g)},
        {"FirstDeltaPartnerLeft",field(crossed?formula.second_out:formula.first_out)},
        {"SecondDeltaPartnerLeft",field(crossed?formula.first_out:formula.second_out)}};
    auto loop=[&](const amp_expression& expr) {
        auto x=eval.get(validation_detail::import_expression(eval.a,expr));
        x.value.finite+=x.value.tree;
        x.value.tree=0;
        return x;
    };
    four_fermion_result result{};
    for (unsigned i=0;i<6;++i) {
        const auto& formula_i=formula.channels[i];
        auto& x=result.channels[i];
        const auto ends=loop(formula_i.vertices),exchange=loop(formula_i.exchange),
                   linked=loop(formula_i.boxes);
        x.vertices=ends.value;
        x.vertices.ir+=eval(formula_i.photon_single).tree;
        x.vertices.finite+=eval(formula_i.photon_finite).tree;
        x.exchange=exchange.value;
        x.boxes=linked.value;
        x.coefficient=eval(formula_i.tree)+x.vertices+x.exchange+x.boxes;
        x.pole2=ends.pole2+exchange.pole2+linked.pole2+eval(formula_i.photon_double).tree;
        const R angle=i>=4?s:i==0 || i==3?u:t;
        const R weight=4*angle*angle*std::abs(sm.particle(g).color);
        const auto project=2*weight*std::conj(x.coefficient.tree);
        x.born=weight*std::norm(x.coefficient.tree);
        x.double_pole=std::real(project*x.pole2);
        x.single_pole=std::real(project*x.coefficient.ir);
        x.finite=std::real(project*x.coefficient.finite);
        result.born+=x.born;
        result.double_pole+=x.double_pole;
        result.single_pole+=x.single_pole;
        result.finite+=x.finite;
    }
    return result;
}

namespace {
void change_charge(const model&,ew_inputs,ew_constants&,const std::vector<std::string>&);
}
neutral_result evaluate_neutral_exchange(const neutral_formula& formula,const model& sm,
                                         long double s,ew_inputs in,
                                         const std::vector<std::string>& charge_at_mz) {
    check(std::isfinite(s) && s!=0,"Neutral exchange requires a finite nonzero invariant");
    const auto& f=sm.particle(formula.field);
    auto ew=electroweak(sm,in).on_shell();
    change_charge(sm,in,ew,charge_at_mz);
    const fermion_loop matter(sm,in);
    sm_counterterms::matter shifts;
    for (const auto& p:sm.particles()) if (p.spin2==1)
        shifts[p.name]=matter.on_shell(p.name,fermion_sector::weak);
    const sm_counterterms ct(sm,in,ew,model_alpha_s(sm),{},shifts);
    check(ct.mass(f.name).tree==C{},"Neutral current requires a massless external fermion");
    evaluator eval(s,in.scale,ct,ew,shifts.at(f.name));
    auto end=[&](const neutral_end& x) {
        return neutral_result::end{eval(x.tree)+eval(x.vertex)+eval(x.counterterm),
            eval(x.photon_double).tree,eval(x.photon_single).tree,eval(x.photon_finite).tree};
    };
    return {end(formula.left),end(formula.right),0,0,0,0,0,0,{}};
}

neutral_result evaluate_neutral_current(const neutral_formula& formula,const model& sm,ew_inputs in) {
    check(formula.boson=="Z","Only an on-shell Z defines this decay");
    const auto& f=sm.particle(formula.field);
    const R s=in.mz*in.mz;
    auto out=evaluate_neutral_exchange(formula,sm,s,in);
    const R weight=2*s*std::abs(f.color)/3;
    for (const auto* e:{&out.left,&out.right}) {
        const auto g=std::conj(e->weak.tree);
        out.born+=weight*std::norm(g);
        out.double_pole+=2*weight*std::real(g*e->photon_double);
        out.single_pole+=2*weight*std::real(g*e->photon_single);
        out.finite+=2*weight*std::real(g*(e->weak.finite+e->photon_finite));
    }
    out.real=integrate_photon(sew_radiative_current(sm,f.name,f.name,"Z"),sm,in);
    out.born_width=out.born/(16*pi*in.mz);
    out.inclusive_width=(out.born+out.finite+out.real.finite)/(16*pi*in.mz);
    return out;
}

charged_result evaluate_charged_exchange(const charged_formula& formula,const model& sm,
                                         long double s,ew_inputs in) {
    check(std::isfinite(s) && s!=0,"Charged exchange requires a finite nonzero invariant");
    const auto& f=sm.particle(formula.field);
    const auto ew=electroweak(sm,in).on_shell();
    const fermion_loop matter(sm,in);
    sm_counterterms::matter shifts;
    for (const auto& p:sm.particles()) if (p.spin2==1)
        shifts[p.name]=matter.on_shell(p.name,fermion_sector::electroweak);
    const sm_counterterms ct(sm,in,ew,model_alpha_s(sm),{},shifts);
    check(ct.mass(f.name).tree==C{} && ct.mass(formula.partner).tree==C{},
          "Charged current requires two massless fermions");
    evaluator eval(s,in.scale,ct,ew,shifts.at(f.name));
    eval.partner=&shifts.at(formula.partner);
    const auto v=eval.get(validation_detail::import_expression(eval.a,formula.vertex));
    const auto total=eval(formula.tree)+v.value+eval(formula.counterterm);
    return {total,v.pole2,0,0,0,0,0,0,{}};
}

charged_result evaluate_charged_current(const charged_formula& formula,const model& sm,ew_inputs in) {
    const auto& f=sm.particle(formula.field);
    const R s=in.mw*in.mw;
    const auto result=evaluate_charged_exchange(formula,sm,s,in);
    const auto& total=result.left;
    const R weight=2*s*std::abs(f.color)/3;
    auto project=[&](C x){return 2*weight*std::real(std::conj(total.tree)*x);};
    const auto real=integrate_photon(sew_radiative_current(sm,f.name,formula.partner,formula.boson),sm,in);
    const R born=weight*std::norm(total.tree),finite=project(total.finite);
    return {total,result.double_coefficient,born,project(result.double_coefficient),project(total.ir),finite,
            born/(16*pi*in.mw),(born+finite+real.finite)/(16*pi*in.mw),real};
}

// Finite change from zero momentum to the real part at the Z pole,
// separately for each requested massive flavor. Use the same two-point
// moments as the on-shell calculation and keep the UV coefficient fixed.
namespace {
void change_charge(const model& sm,ew_inputs in,ew_constants& ew,
                   const std::vector<std::string>& fields) {
    if (fields.empty()) return;
    Algebra ar(&sm.algebra());
    symbolic::inputs d(sm,ar);
    validation::parameters pars;
    for (auto& [key,x]:symbolic::bindings(sm,in)) pars[key]=x;
    std::set<std::string> unique;
    for (const auto& name:fields) {
        const auto& f=sm.particle(name);
        check(f.name==name && f.spin2==1 && f.mass!="0" && unique.insert(name).second,
              "Expected distinct charged fermions for the charge subtraction");
        const R m=pars.at(f.mass).real();
        check(m>0,"Massless flavors already enter the charge at the Z pole");
        const auto q=validation::evaluate_scalar(ar,d.coupling(f,f,"A.+").first,pars);
        auto polarization=[&](R s){
            auto b=sewing_detail::bubble_moments(m*m,m*m,s,in.scale*in.scale);
            return (b[1].value.finite-b[2].value.finite).real();
        };
        ew.charge.finite+=std::norm(q)*std::abs(f.color)/(4*pi*pi)
                             *(polarization(in.mz*in.mz)-polarization(0));
    }
}
}

// Resolve the spin sum a second way in the rest frame of the parent.
// The first fermion travels along +z. Use m/sqrt(E+k) for the small
// component, so that the massless limit has an exact zero.
namespace {
void decay_spins(massive_current_result& x,bool scalar,R colors,R m,R M,R V,R k) {
    const auto& L=x.left;
    const auto& Rr=x.right;
    auto large=[&](R mass){return std::sqrt(std::hypot(mass,k)+k);};
    const R f=large(m),g=x.crossed?std::sqrt(M):large(M);
    const R weight=x.crossed?.5L:scalar?colors:colors/3;
    for (int h:{-1,1}) {
        const R l=h<0?f:m/f,r=h<0?m/f:f;
        for (int j:{-1,0,1}) {
            if (!x.crossed && j==0) continue;
            const R u=x.crossed?g:j>0?g:M/g;
            const R v=x.crossed?g:j>0?-M/g:-g;
            ct_value amp;
            const auto a=l*u*L.primary,b=r*v*Rr.primary;
            const auto t=r*u*L.momentum+l*v*Rr.momentum;
            if (scalar) {
                if (h==j) amp=r*u*L.primary+l*v*Rr.primary;
            } else if (x.crossed) {
                if (j==0) amp=(k*(a+b+M*t)-h*std::hypot(V,k)*(a-b))/V;
                if (j==h) amp=std::sqrt(2.L)*(a-b);
            } else {
                amp=h==j?h*(a-b)-k*t:std::sqrt(2.L)*(a-b);
            }
            x.helicities.push_back({h,j,amp,weight});
        }
    }
}
} // namespace

massive_current_detail::pair_ends massive_current_detail::evaluate_pair_ends(
        const massive_current_formula& f,const model& sm,R s,ew_inputs in,
        massive_current_options options,bool closed) {
    const bool neutral=f.field==f.partner;
    auto ew=electroweak(sm,in).on_shell();
    change_charge(sm,in,ew,options.charge_at_mz);
    const fermion_loop matter(sm,in);
    sm_counterterms::matter shifts;
    for (const auto& p:sm.particles()) if (p.spin2==1)
        shifts[p.name]=matter.on_shell(p.name,neutral?fermion_sector::weak:fermion_sector::electroweak);
    const sm_counterterms ct(sm,in,ew,model_alpha_s(sm),{},shifts);
    const R m=ct.mass(f.field).tree.real(),M=ct.mass(f.partner).tree.real();
    const R V=std::sqrt(s);
    const bool incoming=M>m+V;
    if (closed) {
        check(!f.exchange && neutral && m>0 && M==m && V>0 && V<2*m,
              "Expected a neutral current below pair threshold");
    } else {
        check((m>0 || sm.particle(f.field).mass=="0") &&
              (M>0 || sm.particle(f.partner).mass=="0") && (V>m+M || incoming),
              "Require an open decay and nonzero charged masses");
    }
    evaluator eval(s,in.scale,ct,ew,shifts.at(f.field));
    eval.partner=&shifts.at(f.partner);
    auto end=[&](const massive_end& x) {
        auto vertex=eval(x.vertex),momentum=eval(x.momentum);
        // Pure rational terms from pinched radial integrals carry
        // the same loop order as the scalar masters.
        for (auto* v:{&vertex,&momentum}) {
            v->finite+=v->tree;
            v->tree=0;
        }
        return massive_current_result::end{eval(x.tree)+vertex+eval(x.counterterm),momentum};
    };
    pair_ends out{m,M,end(f.left),end(f.right)};
    if (neutral) {
        // Include the open-line correction once in every helicity.
        // Neither parent spin averaging nor phase space is needed to
        // attach this current to the other fermion line.
        const auto line=evaluate_open_line(f.photon.value().vertex,sm,s,in);
        for (auto* e:{&out.left,&out.right}) {
            const R sign=e==&out.left?1:-1;
            auto shift=[&](const open_value& x,const open_value& y) {
                auto val=[&](C open_value::*part) {
                    return line.loop_factor*(line.primary_coupling*(x.*part)
                                        +sign*line.axial_coupling*(y.*part));
                };
                return ct_value{{},val(&open_value::uv),val(&open_value::single_pole),val(&open_value::finite)};
            };
            e->primary=e->primary+shift(line.primary,line.axial);
            e->momentum=e->momentum+shift(line.momentum,line.axial_momentum);
        }
    }
    return out;
}

static massive_current_result evaluate_pair_current(const massive_current_formula& f,const model& sm,
                                                    R s,ew_inputs in,massive_current_options options) {
    const bool scalar=f.boson=="h",neutral=f.field==f.partner;
    const auto ends=massive_current_detail::evaluate_pair_ends(f,sm,s,in,options,false);
    const auto m=ends.m,M=ends.M;
    const R V=std::sqrt(s);
    const bool incoming=M>m+V;
    massive_current_result out{};
    out.left=ends.left;
    out.right=ends.right;
    out.crossed=incoming;
    const R colors=std::abs(sm.particle(f.field).color);
    const R c=(m*m+M*M-s)/2,delta=c*c-m*m*M*M;
    // Positive q is outgoing. Crossing p changes the sign of its spin
    // sum. Average the parent only, with no final color multiplicity
    // for the decay of an incoming fermion.
    for (int eta:{1,-1}) {
        auto g=(out.left.primary+eta*out.right.primary)/2;
        auto h=(out.left.momentum+eta*out.right.momentum)/2;
        const R weight=scalar?2*colors*(s-4*m*m):4*(incoming?.5L:-colors/3);
        const R b=scalar?1:2*delta/s+3*(c-eta*m*M);
        const R u=scalar?0:(m+eta*M)*delta/s;
        const auto projection=2*weight*std::conj(g.tree);
        out.born+=weight*b*std::norm(g.tree);
        out.single_pole+=std::real(projection*(b*g.ir+u*h.ir));
        out.finite+=std::real(projection*(b*g.finite+u*h.finite));
    }
    const R parent=incoming?M:V;
    decay_spins(out,scalar,colors,m,M,V,std::sqrt(delta)/parent);
    if (f.exchange || options.virtual_only) return out;
    if (neutral) {
        const auto photon=evaluate_massive_photon(f.photon.value(),sm,in,options.cutoff_fraction);
        check(std::abs(photon.born-out.born)<1.e-10L*out.born,"Inconsistent Born projection");
        out.real=photon.real;
    } else {
        const auto radiation=sew_charged_photon(sm,f.field,f.partner,f.boson,incoming);
        out.real=integrate_photon(radiation,sm,in,options.cutoff_fraction);
    }
    const R phase=std::sqrt(delta)/(8*pi*parent*parent*parent);
    out.born_width=phase*out.born;
    out.inclusive_width=phase*(out.born+out.finite+out.real.finite);
    return out;
}

massive_current_result evaluate_massive_current(const massive_current_formula& f,const model& sm,
                                               ew_inputs in,massive_current_options options) {
    check(!f.exchange,"An exchanged current requires an explicit invariant");
    const R mass=f.boson=="h"?in.mh:f.field==f.partner?in.mz:in.mw;
    return evaluate_pair_current(f,sm,mass*mass,in,options);
}

massive_current_result evaluate_massive_exchange(const massive_current_formula& f,const model& sm,
                                                R s,ew_inputs in,massive_current_options options) {
    check(f.exchange && s>0 && std::isfinite(s),"Expected an exchanged current and a timelike invariant");
    return evaluate_pair_current(f,sm,s,in,options);
}

} // namespace hepcat::sm_loop
