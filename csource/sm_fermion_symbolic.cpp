#include "sm_fermion_symbolic.hpp"
#include "loop_sewing.hpp"
#include "sm_weak_sewing.hpp"
#include "validation_numeric.hpp"
#include <cmath>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using ids=std::vector<Id>;
using R=long double;
using C=std::complex<R>;
using sector=fermion_sector;
void check(bool ok,const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}

// Read the two open chiral coefficients by the *end* on the external
// fermion, independent of the model's parameter names. With both brackets
// reversed their signs cancel, as they do on the conjugate W vertex.
std::array<Id,2> chiral(Algebra& a,const model_vertex& row) {
    std::array<Id,2> g{a.integer(0),a.integer(0)};
    const auto& root=a.node(row.expression);
    const auto terms=root.head=="Plus"?root.args:ids{row.expression};
    for (Id term:terms) {
        check(a.node(term).head=="Times","Expected the two open weak brackets");
        int chirality=-1;
        unsigned seen=0;
        ids weight{row.factor};
        for (Id k:a.node(term).args) {
            const auto& chain=a.node(k);
            if (chain.head!="SpinorChain") {
                weight.push_back(k);
                continue;
            }
            check(chain.args.size()==2,"Unexpected momentum insertion in a weak bracket");
            const auto& x=a.node(chain.args[0]);
            const auto& y=a.node(chain.args[1]);
            check(x.head=="Spinor" && y.head=="Spinor" && x.args.size()==3 && y.args.size()==3 &&
                  x.args[1]==y.args[1],"Expected a same-kind weak bracket");
            const auto& type=a.node(x.args[1]).head;
            check(type=="\"Angle\"" || type=="\"Square\"","Unknown spinor type");
            const int i=a.leg(x.args[2]),j=a.leg(y.args[2]);
            const int f=i==3?j:j==3?i:0;
            check((f==1 || f==2) && !(seen&(1u<<f)),"Expected one bracket on each fermion");
            seen|=1u<<f;
            const int h=(type=="\"Square\"")^(f==2);
            check(chirality==-1 || h==chirality,"Inconsistent chiral insertion");
            chirality=h;
            if ((i==3)!=(f==1)) weight.push_back(a.integer(-1));
        }
        check(seen==6,"Missing a weak bracket");
        g[chirality]=a.add({g[chirality],a.mul(weight)});
    }
    return g;
}

const model_vertex& row_for(const model& sm,const std::string& first,const std::string& second,
                            const std::string& boson) {
    const loop_sewing::species legs{first,sm.antiparticle(second),boson};
    const model_vertex* row=nullptr;
    for (const auto& r:sm.vertices()) if (r.legs==legs) {
        check(!row && !r.pending_constructive_derivation,"Unresolved or duplicate fermion input");
        row=&r;
    }
    check(row,"Missing partner for a fermion sewing");
    return *row;
}

// Return the exact coupling products multiplying a momentum spin sum on
// the left, on the right, and a like-end mass spin sum, respectively.
std::array<Id,3> couplings(Algebra& a,const model& sm,const model_particle& f,
                            const model_particle& partner,const std::string& boson) {
    const auto& v=sm.particle(boson);
    const auto& row=row_for(sm,f.name,partner.name,boson);
    if (v.spin2==0) {
        const auto& n=a.node(row.expression);
        check(n.head=="Plus" && n.args.size()==2,"Expected the two equal scalar couplings");
        unsigned seen=0;
        for (auto id:n.args) {
            const auto& b=a.node(id);
            check(b.head=="SpinorChain" && b.args.size()==2,"Invalid scalar bracket");
            const auto& x=a.node(b.args[0]);
            const auto& y=a.node(b.args[1]);
            check(x.head=="Spinor" && y.head=="Spinor" && x.args.size()==3 && y.args.size()==3 &&
                  x.args[1]==y.args[1] && a.leg(x.args[2])==1 && a.leg(y.args[2])==2,
                  "Expected like scalar ends");
            const auto& type=a.node(x.args[1]).head;
            seen|=type=="\"Square\""?1:type=="\"Angle\""?2:0;
        }
        check(seen==3,"Missing one scalar chirality");
        const auto y=normalize_parameter_powers(a,a.pow(row.factor,2));
        return {y,y,y};
    }
    check(v.spin2==2,"Unsupported boson spin");
    const auto& back=row_for(sm,partner.name,f.name,sm.antiparticle(boson));
    if (v.mass=="0") {
        check(row.factor==back.factor,"Unequal helicity coefficients");
        for (auto* r:{&row,&back}) {
            const auto& product=a.node(r->expression);
            check(product.head=="Times" && product.args.size()==2,"Expected minimal vector emission");
            const bool plus=r->legs[2]==v.name;
            bool factor=false,bracket=false;
            for (auto k:product.args) {
                const auto& n=a.node(k);
                if (n.head=="SpinorChain" && n.args.size()==2) {
                    for (unsigned j=0;j<2;++j) {
                        const auto& x=a.node(n.args[j]);
                        check(x.head=="Spinor" && x.args.size()==3 && a.leg(x.args[2])==int(j)+1 &&
                              a.node(x.args[1]).head==(plus?"\"Angle\"":"\"Square\""),
                              "Unexpected emission spinors");
                    }
                    bracket=true;
                } else if (n.args.size()==2) {
                    factor=n.head.substr(n.head.find_last_of(char(96))+1)==(plus?"xFactor":"xTildeFactor") &&
                           a.leg(n.args[0])==1 && a.leg(n.args[1])==2;
                }
            }
            check(factor && bracket,"Unsupported massless-vector insertion");
        }
        const long n=f.color;
        const Id color=v.color==1?a.integer(1):a.exact(mpq_class(n*n-1,2*n));
        const Id w=normalize_parameter_powers(a,a.mul({a.exact(mpq_class(1,2)),color,row.factor,back.factor}));
        return {w,w,w};
    }
    const auto u=chiral(a,row),vbar=chiral(a,back);
    const Id b=a.pow(a.parse(v.mass),2);
    auto product=[&](int i,int j) {
        return normalize_parameter_powers(a,a.mul({a.exact(mpq_class(1,2)),b,u[i],vbar[j]}));
    };
    check(product(0,1)==product(1,0),"A complex mass phase needs two scalar coefficients");
    return {product(0,0),product(1,1),product(0,1)};
}

struct pair_id { Id value,slope; };

// Keep the derivative of every coefficient while forming the two sums.
// This differentiates the explicit s as well as the scalar moments.
fermion_pencil assemble(const model& sm,const std::string& name,sector which) {
    check(!sm.is_feynman() && !sm.has_sewing_flags(),"Expected an elementary constructive model");
    const loop_sewing::planner planner(sm);
    const auto& f=sm.particle(name);
    check(f.name==name && f.spin2==1,"Expected an external SM fermion");
    Algebra a(&sm.algebra());
    const Id zero=a.integer(0),minus=a.integer(-1),half=a.exact(mpq_class(1,2));
    const Id m=a.parse(f.mass),pole=a.pow(m,2),D=a.atom("D");
    const Id norm=a.mul({a.exact(mpq_class(1,16)),a.pow(a.atom("Pi"),-2)});
    auto sub=[&](Id i,Id j){return a.add({i,a.mul({minus,j})});};
    auto sums=[&](Id s) {
        std::array<ids,3> value,slope;
        planner.for_each_cycle({name,f.antiname},[&](const loop_sewing::cycle& c) {
            check(c.corners.size()==2 && !c.closed_fermion && c.symmetry_divisor==1,
                  "Expected two open fermion products");
            auto first=c.corners.back().next,second=planner.conjugate(c.corners.front().next);
            if (sm.particle(first).spin2!=1) std::swap(first,second);
            const auto& inner=sm.particle(first);
            const auto& boson=sm.particle(second);
            check(inner.antiname==first && inner.spin2==1,"Invalid fermion orientation");
            const sector part=boson.mass!="0"?sector::weak:boson.color==1?sector::qed:sector::qcd;
            if (which!=sector::full && part!=which && !(which==sector::electroweak && part!=sector::qcd))
                return true;
            auto weights=couplings(a,sm,f,inner,second);
            const Id mi=a.parse(inner.mass),u=a.pow(mi,2),b=a.pow(a.parse(boson.mass),2);
            weights[2]=a.mul({mi,weights[2]});
            const ids args{s,u,b};
            auto moment=[&](const std::string& head) {
                return pair_id{a.call(head,args),a.call(head+"Prime",args)};
            };
            auto add=[&](pair_id i,pair_id j) {
                return pair_id{a.add({i.value,j.value}),a.add({i.slope,j.slope})};
            };
            auto times=[&](Id k,pair_id i) {
                return pair_id{a.mul({k,i.value}),a.mul({k,i.slope})};
            };
            const auto B=moment("LoopB0"),Q=moment("LoopB1");
            pair_id K,H;
            if (boson.spin2==0) {
                K=times(minus,Q);
                H=times(minus,B);
            } else {
                K=times(sub(a.integer(2),D),Q);
                H=times(D,B);
                if (b!=zero) {
                    // k adj(q) k = (s-q^2) k - k^2 p. The first pinch
                    // is odd, the second leaves an integrated A(a).
                    const auto tad=u==zero?zero:a.call("LoopTadpole",{u});
                    const auto pinch=add(B,{a.mul({a.pow(b,-1),tad}),zero});
                    const auto k=add(B,times(minus,Q));
                    auto longitudinal=times(sub(s,u),k);
                    longitudinal.slope=a.add({longitudinal.slope,k.value});
                    K=add(add(K,pinch),times(a.mul({minus,a.pow(b,-1)}),longitudinal));
                    H=add(H,times(minus,pinch));
                }
            }
            for (unsigned j=0;j<3;++j) {
                const auto spin=j==2?H:K;
                value[j].push_back(a.mul({weights[j],spin.value}));
                slope[j].push_back(a.mul({weights[j],spin.slope}));
            }
            return true;
        });
        std::array<pair_id,3> result;
        for (unsigned j=0;j<3;++j) result[j]={a.add(value[j]),a.add(slope[j])};
        return result;
    };
    const auto off=sums(a.atom("LoopS")),on=sums(pole);
    const Id correction=a.add({a.mul({pole,a.add({on[0].slope,on[1].slope})}),
                               a.mul({a.integer(2),m,on[2].slope})});
    const Id mass=a.add({a.mul({half,m,a.add({on[0].value,on[1].value})}),on[2].value});
    auto make=[&](Id x) {
        return amp_expression(a,a.mul({norm,a.factorSum(x)}),{f.mass,f.mass});
    };
    auto real=[&](Id x) {return x==zero?zero:a.call("LoopRealPart",{a.factorSum(x)});};
    return {make(off[0].value),make(off[1].value),make(off[2].value),
            make(a.mul({minus,real(mass)})),make(real(a.add({on[0].value,correction}))),
            make(real(a.add({on[1].value,correction})))};
}

// Evaluate only after assembling a complete symbolic coefficient. The
// Laurent product must retain epsilon times either pole. In particular
// D B_0 contributes a finite -2 at a nonzero scale.
struct term {
    C finite{};
    R uv=0,ir=0,eps=0;
    bool loop=false;
};
term sum(term a,term b) {
    return {a.finite+b.finite,a.uv+b.uv,a.ir+b.ir,a.eps+b.eps,a.loop||b.loop};
}
term multiply(term a,term b) {
    check(!a.loop || !b.loop,"Product exceeds one-loop order");
    return {a.finite*b.finite+a.eps*(b.uv+b.ir)+b.eps*(a.uv+a.ir),
            a.uv*b.finite.real()+b.uv*a.finite.real(),a.ir*b.finite.real()+b.ir*a.finite.real(),
            a.eps*b.finite.real()+b.eps*a.finite.real(),a.loop||b.loop};
}

struct evaluate {
    const Algebra& a;
    const validation::parameters& pars;
    R s,mu2;
    std::map<Id,term> cache;
    std::map<std::array<Id,3>,std::array<ew_function,4>> pairs;

    term get(Id i) {
        const auto it=cache.find(i);
        if (it!=cache.end()) return it->second;
        return cache.emplace(i,visit(i)).first->second;
    }
    R scalar(Id i) {
        const auto t=get(i);
        check(!t.loop && !t.eps && t.finite.imag()==0,"Expected a real scalar input");
        return t.finite.real();
    }
    term visit(Id i) {
        const auto& n=a.node(i);
        const auto& h=n.head;
        const auto& v=n.args;
        if (h=="LoopS" && !n.compound) return {s};
        if (h=="D" && !n.compound) return {4.L,0,0,-2};
        if (h=="Plus") {
            term result{};
            for (Id k:v) result=sum(result,get(k));
            return result;
        }
        if (h=="Times") {
            // A massless residue has zero coefficient multiplying the
            // singular derivative of the scaleless pair. Eliminate it first.
            for (Id k:v) if (a.node(k).head=="ModelParameter" || a.node(k).head=="Power")
                if (scalar(k)==0) return {};
            term result{1.L};
            for (Id k:v) result=multiply(result,get(k));
            return result;
        }
        if (h=="LoopRealPart" && v.size()==1) {
            auto x=get(v[0]);
            x.finite=x.finite.real();
            return x;
        }
        if (h=="LoopTadpole" && v.size()==1) {
            const R u=scalar(v[0]);
            return {u?u*(1+std::log(mu2/u)):0,u,0,0,true};
        }
        if ((h=="LoopB0" || h=="LoopB1" || h=="LoopB0Prime" || h=="LoopB1Prime") && v.size()==3) {
            const unsigned index=h[5]-'0';
            const bool prime=h.size()>6;
            const R x=scalar(v[0]),u=scalar(v[1]),b=scalar(v[2]);
            if (!x && !u && !b) {
                check(!prime,"Undefined scaleless slope");
                const R pole=1.L/(index+1);
                return {0.L,pole,-pole,0,true};
            }
            auto [result,fresh]=pairs.try_emplace(std::array<Id,3>{v[0],v[1],v[2]});
            if (fresh) result->second=sewing_detail::bubble_moments(u,b,x,mu2);
            const auto& p=result->second[index];
            const auto& t=prime?p.slope:p.value;
            return {t.finite,t.uv,t.ir,0,true};
        }
        return {validation::evaluate_scalar(a,i,pars)};
    }
};
} // namespace

fermion_pencil sew_fermion(const model& sm,const std::string& field,sector which) {
    return assemble(sm,field,which);
}

ew_term evaluate_fermion(const amp_expression& expression,const model& sm,R s,
                         ew_inputs in,R alpha_s) {
    check(!sm.is_feynman() && !sm.has_sewing_flags(),"Expected an elementary constructive model");
    check(std::isfinite(s) && std::isfinite(alpha_s) && alpha_s>=0 && in.mw<in.mz,
          "Invalid fermion coefficient inputs");
    for (R x:{in.scale,in.mw,in.mz,in.mh,in.alpha})
        check(x>0 && std::isfinite(x),"Invalid mass, scale or coupling");
    const R pi=std::acos(-1.L),cw=in.mw/in.mz;
    validation::parameters p{{"EE",std::sqrt(4*pi*in.alpha)},{"GG",std::sqrt(4*pi*alpha_s)},
                             {"SW",std::sqrt((1-cw)*(1+cw))},{"MW",in.mw},{"Mh",in.mh},{"MZ",in.mz}};
    constexpr const char* names[]={"t","b","c","s","u","d","e","m","l"};
    for (unsigned i=0;i<in.masses.size();++i) {
        check(std::isfinite(in.masses[i]) && in.masses[i]>=0,"Invalid fermion mass");
        p[sm.particle(names[i]).mass]=in.masses[i];
    }
    const auto parameters=validation::model_parameters(sm,p);
    Algebra a;
    const Id root=validation_detail::import_expression(a,expression);
    const auto v=evaluate{a,parameters,s,in.scale*in.scale,{},{}}.get(root);
    check(std::isfinite(v.uv) && std::isfinite(v.ir) && std::isfinite(v.finite.real()) &&
          std::isfinite(v.finite.imag()),"Nonfinite fermion coefficient");
    return {v.uv,v.ir,v.finite};
}
} // namespace hepcat::sm_loop
