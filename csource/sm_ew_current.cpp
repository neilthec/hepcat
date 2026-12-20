#include "sm_ew_current.hpp"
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

// Three inverse denominators, three squared masses, the invariant,
// D and (D-2). Only two external directions are available. Negative
// powers occur only on monomials. Leave D free through integration.
using powers=std::array<int,9>;
struct poly {
    std::map<powers,mpq_class> terms;
    poly()=default;
    poly(long x) { if (x) terms[{}]=x; }
    static poly atom(unsigned i,int n=1) {
        powers e{}; e[i]=n;
        poly p; p.terms[e]=1;
        return p;
    }
    void add(const powers& e,const mpq_class& x) {
        if ((terms[e]+=x)==0) terms.erase(e);
    }
    friend poly operator+(poly a,const poly& b) {
        for (auto& [e,x]:b.terms) a.add(e,x);
        return a;
    }
    friend poly operator-(poly a,const poly& b) {
        for (auto& [e,x]:b.terms) a.add(e,-x);
        return a;
    }
    friend poly operator*(const poly& a,const poly& b) {
        poly c;
        for (auto& [e,x]:a.terms) for (auto& [f,y]:b.terms) {
            auto h=e;
            for (unsigned i=0;i<h.size();++i) h[i]+=f[i];
            c.add(h,x*y);
        }
        return c;
    }
    friend poly operator/(poly p,long n) {
        for (auto& [e,x]:p.terms) x/=n;
        return p;
    }
};
const auto k2=poly::atom(0)+poly::atom(3),m0=poly::atom(3),m1=poly::atom(4);
const auto m2=poly::atom(8);
const auto s=poly::atom(5),D=poly::atom(6);
const auto kp=(k2-m1-poly::atom(1))/2,kq=(k2-m2-poly::atom(2))/2;
const auto transverse=(k2+4*kp*kq*poly::atom(5,-1))*poly::atom(7,-1);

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

// Remaining integrals are C(0,0,s), three tadpoles and B_j for j=0,1,2.
// B_j contains x^j, with x on the second line. Slot 13 has no integral.
using basis=std::array<poly,14>;
basis reduce(const poly& numerator) {
    basis out;
    auto mass=[](int i){return i==2?m2:i?m1:m0;};
    auto gap=[](int i,int j)->poly {return i && j && i!=j?s:0;};
    auto c=[&](int i,int j){return mass(i)+gap(i,j)-mass(j);};
    for (const auto& [e,w]:numerator.terms) {
        powers r=e;
        std::vector<int> den,num;
        for (int i=0;i<3;++i) {
            if (!e[i]) den.push_back(i);
            for (int j=1;j<e[i];++j) num.push_back(i);
            r[i]=0;
        }
        poly p; p.add(r,w);
        auto add=[&](int pos,const poly& factor=1){out[pos]=out[pos]+p*factor;};
        if (den.empty()) continue;
        if (den.size()==3) { add(0); continue; }
        check(num.size()<=2,"Triangle rank above two after pinching");
        int i=den[0];
        if (den.size()==1) {
            poly v=1;
            for (int l:num) v=v*c(i,l);
            if (num.size()==2) {
                const auto l=num[0],t=num[1];
                v=v+2*(gap(i,l)+gap(i,t)-gap(l,t))*mass(i)*poly::atom(6,-1);
            }
            add(i+1,v);
            continue;
        }
        const auto j=den[1],base=i?10:j==1?4:7;
        if (num.empty()) { add(base); continue; }
        const auto l=num.front();
        const auto h=gap(j,l)-gap(i,j)-gap(i,l),d=c(i,l);
        if (num.size()==1) {
            add(j+1);
            add(base,d);
            add(base+1,h);
        } else {
            check(l==num[1],"Expected one missing denominator");
            const auto t=gap(i,j),u=mass(j)-mass(i)-t,g=2*gap(i,l);
            add(j+1,c(j,i)+2*d+2*h);
            add(base,d*d+g*mass(i));
            add(base+1,2*d*h+g*u);
            add(base+2,h*h+g*t);
            add(13,g*(mass(i)+u/2+t/3));
        }
    }
    return out;
}

Id insert(Algebra& a,const basis& coefficients,Id u,Id v,Id b,Id invariant) {
    const auto zero=a.integer(0),dim=a.atom("D");
    std::array<Id,9> vars{zero,zero,zero,u,v,invariant,dim,a.add({dim,a.integer(-2)}),b};
    // Combine equal moments and equal masses before building the
    // expression. D/(D-2) = 1+2/(D-2), also before taking any limits.
    std::map<Id,poly> by_master;
    for (unsigned i=0;i<coefficients.size();++i) {
        Id master=a.integer(1);
        if (!i) master=a.call("LoopC0",{zero,invariant,zero,u,v,b});
        if (i>=1 && i<=3) {
            const auto mass=i==1?u:i==2?v:b;
            if (mass==zero) continue;
            master=a.call("LoopTadpole",{mass});
        }
        if (i>=4 && i<=12) master=a.call("LoopB"+std::to_string((i-4)%3),
            {i<10?zero:invariant,i<10?u:v,i<7?v:b});
        auto& p=by_master[master];
        for (const auto& [index,w]:coefficients[i].terms) {
            auto e=index;
            if ((e[3]>0 && u==zero) || (e[4]>0 && v==zero) || (e[8]>0 && b==zero)) continue;
            for (unsigned j:{4u,5u,8u}) for (unsigned k=3;k<j;++k)
                if (vars[k]==vars[j]) { e[k]+=e[j]; e[j]=0; break; }
            auto coeff=w;
            while (e[6]>0 && e[7]==-1) {
                --e[6];
                auto t=e; t[7]=0;
                p.add(t,coeff);
                coeff*=2;
            }
            p.add(e,coeff);
        }
    }
    std::vector<Id> sum;
    for (const auto& [master,p]:by_master) {
        std::vector<Id> terms;
        for (const auto& [e,w]:p.terms) {
            std::vector<Id> factors{a.exact(w)};
            for (unsigned j=3;j<e.size();++j)
                if (e[j]) factors.push_back(a.pow(vars[j],e[j]));
            terms.push_back(a.mul(factors));
        }
        if (!terms.empty()) sum.push_back(a.mul({a.add(terms),master}));
    }
    return sum.empty()?zero:a.add(sum);
}
} // namespace

neutral_formula sew_neutral_current(const model& sm,const std::string& field) {
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    const auto& f=sm.particle(field);
    check(f.spin2==1 && f.name==field,"Supply the fermion, not its conjugate");
    const std::vector<std::string> legs{field,f.antiname,"Z"};
    const auto zero=a.integer(0),inv=a.atom("LoopS"),half=a.exact(mpq_class(1,2));
    auto sq=[&](Id x){return a.pow(x,2);};
    auto z=d.coupling(f,f,"Z");
    std::array<Id,2> tree{z.first,z.second},vertex{zero,zero};
    Id charge=zero;
    unsigned nf=0,nv=0;
    loop_sewing::planner plan(sm);
    loop_sewing::options options;
    options.proper_only=true;
    static const auto conserving=reduce(through_fermion(false));
    static const auto reversed=reduce(through_fermion(true));
    static const auto vectors=reduce(through_vectors());
    plan.for_each_cycle(legs,[&](const auto& cycle){
        check(cycle.corners.size()==3,"Unexpected neutral cycle");
        const auto& first=cycle.corners[0].next;
        const auto& second=cycle.corners[1].next;
        const auto& r=sm.particle(first);
        const auto& t=sm.particle(second);
        if (!r.spin2 || !t.spin2 || !sm.particle(cycle.corners[2].next).spin2)
            return true; // A scalar at a massless external end has zero Yukawa coupling.
        if (r.mass=="0" && r.spin2==2) {
            if (r.color==1) charge=d.coupling(f,f,first).first;
            return true; // strong correction is a different coupling order
        }
        check(second==cycle.corners[2].next,"Unexpected mixed neutral pair");
        bool ff=r.spin2==2;
        const auto& partner=ff?t:r;
        const auto& boson=ff?r:t;
        check(partner.spin2==1 && boson.spin2==2 && boson.mass!="0","Expected a massive link");
        const auto b=boson.name=="Z"?inv:sq(d.mass(boson.name));
        const auto m=partner.name==field?zero:sq(d.mass(partner.name));
        const auto g=d.coupling(f,partner,ff?plan.conjugate(first):second);
        const auto inner_z=d.coupling(partner,partner,"Z");
        Id normal,flip=zero;
        if (ff) {
            ++nf;
            normal=insert(a,conserving,b,m,m,inv);
            if (m!=zero) flip=insert(a,reversed,b,m,m,inv);
        } else {
            ++nv;
            check(second=="W-" || second=="W+","Expected charged vector pair");
            normal=a.mul({d.gz,a.integer(second=="W-"?1:-1),insert(a,vectors,m,b,b,inv)});
        }
        for (int j=0;j<2;++j) {
            const auto term=ff?a.add({a.mul({j?inner_z.second:inner_z.first,normal}),
                                      a.mul({j?inner_z.first:inner_z.second,flip})}):normal;
            vertex[j]=a.add({vertex[j],a.mul({sq(j?g.second:g.first),term})});
        }
        return true;
    },options);
    check(nf && nv,"Incomplete neutral-current model");
    const auto norm=a.mul({a.exact(mpq_class(1,16)),a.pow(a.atom("Pi"),-2)});
    auto expr=[&](Id i){return amp_expression(a,i,{"0","0",sm.particle("Z").mass});};
    const auto projected=current_projection();
    const auto L=a.atom("LoopTimelikeLog");
    auto end=[&](unsigned j) {
        auto born=expr(tree[j]);
        auto var=symbolic_parameter_variation(sm,legs,born);
        const auto ct=a.add({validation_detail::import_expression(a,var),
            a.mul({tree[j],a.add({a.atom(j?"DeltaRight":"DeltaLeft"),a.mul({half,a.atom("DeltaZZ")})})}),
            a.mul({half,charge,a.atom("DeltaAZ")})});
        const auto q=a.mul({norm,sq(charge),tree[j]});
        auto dbl=a.integer(long(projected.double_pole)),single=a.integer(long(projected.single_pole));
        const auto finite=a.integer(long(projected.finite));
        return neutral_end{born,expr(a.mul({norm,vertex[j]})),expr(ct),
            expr(a.mul({q,dbl})),expr(a.mul({q,a.add({single,a.mul({L,dbl})})})),
            expr(a.mul({q,a.add({finite,a.mul({L,single}),a.mul({half,sq(L),dbl})})}))};
    };
    return {field,end(0),end(1),nf,nv};
}

charged_formula sew_charged_current(const model& sm,const std::string& field,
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
    const auto z=a.pow(d.mass("Z"),2);
    Id vertex=zero;
    unsigned nf=0,nv=0;
    loop_sewing::planner plan(sm);
    loop_sewing::options options;
    options.proper_only=true;
    static const auto ff=reduce(through_fermion(false)),aa=reduce(through_fermion(false,true));
    static const auto vv=reduce(through_vectors()),va=reduce(through_vectors(true));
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
            const auto h=insert(a,photon?va:vv,zero,photon?zero:z,inv,inv);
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
    check(t>0 && a>=0 && b>=0 && ((b==c && a+b>0) || (a==0 && b>0 && c==t)),"Unsupported neutral triangle");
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
    std::map<Id,term> values;
    std::map<std::array<Id,3>,std::array<ew_function,4>> pairs;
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
        if (h=="LoopS") return {invariant};
        if (h=="LoopTimelikeLog") return {C(std::log(mu2/invariant),pi)};
        if (h=="Pi") return {pi};
        if (h=="D") return {4.L,-2.L};
        if (h=="DeltaLeft") return {V::variation(f.left)};
        if (h=="DeltaRight") return {V::variation(f.right)};
        if (h=="DeltaPartnerLeft" && partner) return {V::variation(partner->left)};
        if (h=="DeltaWW") return {V::variation(ew.ww)};
        if (h=="DeltaZZ") return {V::variation(ew.zz)};
        if (h=="DeltaAZ") return {V::variation(ew.az)};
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
        if (h=="LoopC0") {
            check(v.size()==6 && scalar(0)==0 && scalar(2)==0,"Expected massless current ends");
            const R t=scalar(1),u=scalar(3),b=scalar(4),c=scalar(5);
            // (4 pi)^eps / Gamma(1-eps) stripped. In the second soft
            // triangle Delta=t*y*(1-x). There is no timelike cut there.
            if (u==0 && b==0 && (c==0 || c==t)) {
                const R coeff=c==0?1/t:-.5L/t;
                const C L(std::log(mu2/t),c==0?pi:0);
                return {V{{},{},coeff*L,coeff*(L*L/2.L+(c==0?0.L:pi*pi/6))},{},{},coeff};
            }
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

neutral_result evaluate_neutral_current(const neutral_formula& formula,const model& sm,ew_inputs in) {
    const auto& f=sm.particle(formula.field);
    const auto ew=electroweak(sm,in).on_shell();
    const fermion_loop matter(sm,in);
    sm_counterterms::matter shifts;
    for (const auto& p:sm.particles()) if (p.spin2==1)
        shifts[p.name]=matter.on_shell(p.name,fermion_sector::weak);
    const sm_counterterms ct(sm,in,ew,.118L,{},shifts);
    check(ct.mass(f.name).tree==C{},"Neutral current requires a massless external fermion");
    const R s=in.mz*in.mz;
    evaluator eval(s,in.scale,ct,ew,shifts.at(f.name));
    auto end=[&](const neutral_end& x) {
        return neutral_result::end{eval(x.tree)+eval(x.vertex)+eval(x.counterterm),
            eval(x.photon_double).tree,eval(x.photon_single).tree,eval(x.photon_finite).tree};
    };
    neutral_result out{end(formula.left),end(formula.right),0,0,0,0,0,0,{}};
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

charged_result evaluate_charged_current(const charged_formula& formula,const model& sm,ew_inputs in) {
    const auto& f=sm.particle(formula.field);
    const auto ew=electroweak(sm,in).on_shell();
    const fermion_loop matter(sm,in);
    sm_counterterms::matter shifts;
    for (const auto& p:sm.particles()) if (p.spin2==1)
        shifts[p.name]=matter.on_shell(p.name,fermion_sector::electroweak);
    const sm_counterterms ct(sm,in,ew,.118L,{},shifts);
    check(ct.mass(f.name).tree==C{} && ct.mass(formula.partner).tree==C{},
          "Charged current requires two massless fermions");
    const R s=in.mw*in.mw;
    evaluator eval(s,in.scale,ct,ew,shifts.at(f.name));
    eval.partner=&shifts.at(formula.partner);
    const auto v=eval.get(validation_detail::import_expression(eval.a,formula.vertex));
    const auto total=eval(formula.tree)+v.value+eval(formula.counterterm);
    const R weight=2*s*std::abs(f.color)/3;
    auto project=[&](C x){return 2*weight*std::real(std::conj(total.tree)*x);};
    const auto real=integrate_photon(sew_radiative_current(sm,f.name,formula.partner,formula.boson),sm,in);
    const R born=weight*std::norm(total.tree),finite=project(total.finite);
    return {total,v.pole2,born,project(v.pole2),project(total.ir),finite,
            born/(16*pi*in.mw),(born+finite+real.finite)/(16*pi*in.mw),real};
}
} // namespace hepcat::sm_loop
