#include "sm_pair_charged_bridge.hpp"
#include "sm_massive_current.hpp"
#include "sm_current_reduction.hpp"
#include "sm_symbolic_inputs.hpp"
#include "loop_sewing.hpp"

namespace hepcat::sm_loop {
namespace {
using namespace current_reduction;
void require(bool ok,const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}
using word=std::string;
// An alternating product of two-component momentum matrices and
// adjugates. A word with no letters is a like-spinor contraction.
struct chain {
    std::map<word,poly> entries;
    chain()=default;
    explicit chain(word w) { entries.emplace(w,1); }
    friend chain operator+(chain x,const chain& y) {
        for (const auto& [w,c]:y.entries) x.entries[w]=x.entries[w]+c;
        return x;
    }
    friend chain operator*(const poly& t,chain x) {
        for (auto& [_,c]:x.entries) c=t*c;
        return x;
    }
    friend chain operator-(chain x,const chain& y) {return x+(-1)*y;}
    friend chain operator*(const chain& x,const chain& y) {
        chain t;
        for (const auto& [u,b]:x.entries) for (const auto& [v,d]:y.entries)
            t.entries[u+v]=t.entries[u+v]+b*d;
        return t;
    }
};

const auto m=poly::atom(9),M=poly::atom(10),c=poly::atom(11),inv_gram=poly::atom(12,-1);
const auto K=poly::atom(13),A=poly::atom(14);
const auto kp=(k2+M*M-m1-poly::atom(1))/2,kq=(k2+m*m-m2-poly::atom(2))/2;
const chain k("k"),p("p"),q("q"),a("a"),one("");
poly dot(char i,char j) {
    if (j<i) std::swap(i,j);
    if (i=='a') {
        require(j!='a',"Two external insertions");
        return j=='k'?K:A;
    }
    if (i==j) return i=='k'?k2:i=='p'?M*M:m*m;
    if (i=='k') return j=='p'?kp:kq;
    return c;
}
poly inner(const chain& u,const chain& v) {
    poly result;
    for (const auto& [i,x]:u.entries) for (const auto& [j,y]:v.entries) {
        require(i.size()==1 && j.size()==1,"Expected single dyads");
        result=result+x*y*dot(i[0],j[0]);
    }
    return result;
}
chain closure(const word& w) {
    if (w.empty()) return D*one;
    const auto tail=w.substr(1);
    return 2*chain(tail+w[0])-chain(w.substr(0,1))*closure(tail);
}
chain close(const chain& x) {
    chain result;
    for (const auto& [w,b]:x.entries) result=result+b*closure(w);
    return result;
}

// During reordering there are only four possible residual words:
// 1, a, k and a adj(k). Moving p into the right spinor swaps the
// end on which the remaining product acts. A stripped q does not.
struct ordered {
    std::array<std::map<word,poly>,2> terms;
    void sort(word w,int flip,poly weight) {
        if (weight.terms.empty()) return;
        if (!w.empty() && w.front()=='q') return sort(w.substr(1),flip,m*weight);
        if (!w.empty() && w.back()=='p') return sort(w.substr(0,w.size()-1),1-flip,M*weight);
        auto rank=[](char t){return t=='q'?0:t=='a'?1:t=='k'?2:3;};
        for (unsigned i=1;i<w.size();++i) {
            const char x=w[i-1],y=w[i];
            if (rank(x)<rank(y)) continue;
            auto v=w;
            v.erase(i-1,2);
            if (x==y) return sort(v,flip,dot(x,y)*weight);
            sort(v,flip,2*dot(x,y)*weight);
            std::swap(w[i-1],w[i]);
            return sort(w,flip,(-1)*weight);
        }
        terms[flip][w]=terms[flip][w]+weight;
    }
};
using projection=std::array<std::array<poly,2>,2>;
projection project(const chain& x,bool scalar) {
    ordered o;
    for (const auto& [w,t]:x.entries) o.sort(w,0,t);
    // k_parallel = alpha p + beta q, G = p² q² - (p,q)².
    static const auto alpha=inv_gram*(m*m*kp-c*kq), beta=inv_gram*(M*M*kq-c*kp);
    static const auto radial=(k2-alpha*kp-beta*kq)*poly::atom(7,-1);
    projection out;
    for (int j=0;j<2;++j) for (const auto& [w,t]:o.terms[j]) {
        if (w=="a" || w=="ak") {
            if (w=="a") out[j][0]=out[j][0]+t;
            else {
                out[1-j][0]=out[1-j][0]+M*alpha*t;
                out[j][0]=out[j][0]-m*beta*t;
                out[j][1]=out[j][1]+2*beta*t;
            }
            continue;
        }
        require(w.empty() || w=="k","Unreduced open word");
        poly plain,contracted;
        for (const auto& [exp,coeff]:t.terms) {
            auto e=exp;
            require(e[13]+e[14]==(scalar?0:1),"Lost a polarization end");
            e[13]=e[14]=0;
            (exp[13]?contracted:plain).add(e,coeff);
        }
        const auto b=plain+(alpha+beta)*contracted;
        const int slot=scalar?0:1;
        if (w.empty()) out[j][slot]=out[j][slot]+b;
        else {
            // <(k,a) k> = (k_parallel,a) k_parallel
            //             + k_perp² (a-a_parallel)/(D-2).
            const auto u=radial*contracted;
            out[j][0]=out[j][0]+u;
            out[j][slot]=out[j][slot]+m*(beta*b-(M*M-c)*inv_gram*u);
            out[1-j][slot]=out[1-j][slot]+M*(alpha*b-(m*m-c)*inv_gram*u);
        }
    }
    return out;
}

// The common k link joins the two fermion ends. The next two
// links meet at the external boson, at momenta k-p and q-k.
chain fermion_pair(bool scalar,bool vector_link,bool photon,bool q_momentum,bool p_momentum,
                   const chain& insertion) {
    auto product=(q_momentum?q-k:one)*(scalar?one:insertion)*(p_momentum?p-k:one);
    if (!vector_link) return (-1)*product;
    const auto metric=close(product);
    return photon?metric:metric-poly::atom(3,-1)*(k*product*k);
}

chain boson_pair(bool scalar,bool x_vector,bool y_vector,bool x_light,bool y_light,bool momentum,
                 const chain& insertion) {
    const auto x=q-k,y=k-p,z=p-q;
    const auto ix=x_light?poly{}:poly::atom(8,-1),iy=y_light?poly{}:poly::atom(4,-1);
    const auto X=[&](const chain& r){return r-ix*inner(x,r)*x;};
    const auto Y=[&](const chain& r){return r-iy*inner(y,r)*y;};
    const auto middle=momentum?k:one;
    if (!x_vector && !y_vector) return (-1)*middle;
    if (!x_vector) return middle*Y(insertion);
    if (!y_vector) return X(insertion)*middle;
    const auto linked=close(middle)-ix*(x*middle*x)-iy*(y*middle*y)
                              +ix*iy*inner(x,y)*(x*middle*y);
    if (scalar) return linked;
    return inner(x-y,insertion)*linked+X(y-z)*middle*Y(insertion)+X(insertion)*middle*Y(z-x);
}

using pair=std::array<Id,2>;
struct assemble {
    Algebra a;
    symbolic::inputs d;
    Id zero,inv;
    std::array<Id,2> masses;
    std::array<pair,2> sum;
    bool scalar;

    assemble(const model& sm,const std::string& f,const std::string& g,bool h)
      : a(&sm.algebra()),d(sm,a),zero(a.integer(0)),inv(a.atom("LoopS")),
        masses{d.mass(f),d.mass(g)},sum{pair{zero,zero},pair{zero,zero}},scalar(h) {}

    // Cache only basis reductions that do not depend on a mass, a
    // coupling or even a model. The key records the spin products.
    template<typename Build>
    void append(unsigned key,Build build,Id u,Id v,Id w,pair weights) {
        if (weights[0]==zero && weights[1]==zero) return;
        using tensor=std::array<std::array<basis,2>,2>;
        static thread_local std::map<unsigned,tensor> cache;
        const auto code=key*2+scalar;
        if (!cache.count(code)) {
            const auto result=project(build(),scalar);
            tensor terms;
            for (int i=0;i<2;++i) for (int j=0;j<2;++j)
                terms[i][j]=reduce(result[i][j],true);
            cache.emplace(code,std::move(terms));
        }
        const auto& terms=cache.at(code);
        for (int flip=0;flip<2;++flip) for (int slot=0;slot<2;++slot) {
            auto integral=insert(a,terms[flip][slot],u,v,w,inv,masses);
            if (integral==zero) continue;
            for (int j=0;j<2;++j) {
                auto& entry=sum[j^flip][slot];
                entry=a.add({entry,a.mul({weights[j],integral})});
            }
        }
    }
};
enum class current_mode { decay,neutral_exchange,charged_exchange,charged_divergence };

massive_current_formula make_current(const model& sm,const std::string& field,
                                     const std::string& partner,const std::string& boson,current_mode mode,
                                     bool gluon=false) {
    const bool exchange=mode!=current_mode::decay;
    const bool longitudinal=mode==current_mode::charged_divergence;
    const auto& f=sm.particle(field);
    const auto& g=sm.particle(partner);
    const bool scalar=boson=="h",neutral=field==partner;
    require(f.name==field && g.name==partner && f.spin2==1 && g.spin2==1 &&
            (f.mass!="0" || g.mass!="0"),"Expected a massive fermion current");
    if (gluon)
        require(exchange && !neutral && f.color==3 && g.color==3,
                "The gluon projection requires a charged quark transition");
    const bool electromagnetic=boson=="A.+";
    require(mode==current_mode::neutral_exchange ? neutral && (boson=="Z" || electromagnetic) :
            neutral ? !exchange && (boson=="Z" || scalar) : (boson=="W+" || boson=="W-"),
            "Expected a neutral pair or a charged doublet");
    // Retain the independently contracted divergence when the other
    // charged end is not conserved. Project it as a scalar only after
    // inserting p-q at the source, before the spinor reductions.
    const auto insertion=longitudinal?p-q:a;
    assemble graph(sm,field,partner,scalar || longitudinal);
    auto& d=graph.d;
    auto& ar=graph.a;
    const auto zero=graph.zero;
    const auto half=ar.exact(mpq_class(1,2));
    const auto norm=ar.mul({ar.exact(mpq_class(1,16)),ar.pow(ar.atom("Pi"),-2)});
    auto coupling=[&](const model_particle& l,const model_particle& r,const std::string& name){
        auto v=d.coupling(l,r,name);
        return pair{v.first,v.second};
    };
    const auto tree=coupling(f,g,boson);
    const std::vector<std::string> legs{field,g.antiname,boson};
    auto mass2=[&](const model_particle& x) {
        return !exchange && x.name==sm.particle(boson).name?graph.inv:ar.pow(d.mass(x.name),2);
    };
    Id charge=zero;
    unsigned nf=0,nv=0;
    loop_sewing::planner plan(sm);
    loop_sewing::options options;
    options.proper_only=true;
    plan.for_each_cycle(legs,[&](const auto& cycle) {
        require(cycle.corners.size()==3,"Unexpected massive current cycle");
        const auto& first=cycle.corners[0].next;
        const auto& second=cycle.corners[1].next;
        const auto& third=cycle.corners[2].next;
        const auto& r=sm.particle(first);
        const auto& x=sm.particle(third);  // q-k
        const auto& y=sm.particle(second); // k-p
        if (r.spin2!=1) {
            require(x.spin2==1 && y.spin2==1,"Expected a fermion pair");
            if (gluon?r.color!=8:r.color!=1) return true;
            // A singlet current is unchanged by the two color insertions
            // up to the fundamental Casimir.
            const auto color=gluon?ar.exact(mpq_class(4,3)):ar.integer(1);
            const bool vector=r.spin2==2,light=r.mass=="0";
            if (light && neutral) {
                charge=coupling(f,f,first)[0];
                return true; // grouped with the diagonal photon subtraction
            }
            const auto left=coupling(f,x,plan.conjugate(first));
            const auto right=coupling(g,y,plan.conjugate(first));
            const auto center=coupling(x,y,boson);
            ++nf;
            for (int l=0;l<=1;++l) for (int t=0;t<=1;++t) {
                pair weights;
                for (int j=0;j<2;++j) {
                    // Read the chiral coupling before appending each
                    // matrix. A mass joins like ends, a momentum swaps them.
                    const auto mid=j^vector^t;
                    const auto last=mid^(!scalar)^l;
                    weights[j]=ar.mul({color,left[last],center[mid],right[j],
                            l?ar.integer(1):d.mass(x.name),t?ar.integer(1):d.mass(y.name)});
                }
                graph.append((longitudinal<<7)|(vector<<3)|(light<<2)|(l<<1)|t,
                    [&]{return fermion_pair(scalar,vector,light,l,t,insertion);},
                    mass2(r),mass2(y),mass2(x),weights);
            }
        } else {
            if (gluon) return true;
            const bool xv=x.spin2==2,yv=y.spin2==2,xl=x.mass=="0",yl=y.mass=="0";
            const auto left=coupling(f,r,third);
            const auto right=coupling(g,r,second);
            Id center;
            if (!xv && !yv) center=d.scalar(3);
            else if (scalar || !xv || !yv) {
                // The matched hVV product fixes the two equal vector ends.
                center=ar.mul({ar.integer(scalar?2:-2),mass2(xv?x:y),ar.pow(d.v,-1)});
            } else {
                const int sign=neutral?(second=="W-"?1:-1):((boson=="W-")==(first==field)?1:-1);
                center=ar.mul({ar.integer(sign),xl||yl||electromagnetic?d.e:d.gz});
            }
            ++nv;
            for (int t=0;t<=1;++t) {
                pair weights;
                for (int j=0;j<2;++j)
                    weights[j]=ar.mul({left[j^yv^t],center,right[j],t?ar.integer(1):d.mass(r.name)});
                graph.append((longitudinal<<7)|32|(xv<<4)|(yv<<3)|(xl<<2)|(yl<<1)|t,
                    [&]{return boson_pair(scalar,xv,yv,xl,yl,t,insertion);},
                    mass2(r),mass2(y),mass2(x),weights);
            }
        }
        return true;
    },options);
    require(gluon?nf==1 && !nv:nf && nv,"Missing proper current insertions");
    auto expr=[&](Id i){return amp_expression(ar,i,{f.mass,g.mass,sm.particle(boson).mass});};
    auto end=[&](unsigned j) {
        auto born=expr(tree[j]);
        auto var=symbolic_parameter_variation(sm,legs,born);
        const auto a1=ar.atom(j?"DeltaRight":"DeltaLeft");
        const auto a2=scalar?ar.atom(j?"DeltaLeft":"DeltaRight"):
                       neutral?a1:ar.atom(j?"DeltaPartnerRight":"DeltaPartnerLeft");
        const auto fields=ar.add({a1,a2,ar.atom(scalar?"DeltaHH":electromagnetic?"DeltaAA":
                                                 neutral?"DeltaZZ":"DeltaWW")});
        const auto mixed=electromagnetic?coupling(f,f,"Z")[j]:charge;
        const auto ct=ar.add({validation_detail::import_expression(ar,var),
            ar.mul({tree[j],half,fields}),scalar||!neutral?zero:
            ar.mul({half,mixed,ar.atom(electromagnetic?"DeltaZA":"DeltaAZ")})});
        return massive_end{born,expr(ar.mul({norm,graph.sum[j][0]})),
                          expr(ar.mul({norm,graph.sum[j][1]})),expr(ct)};
    };
    std::optional<massive_photon_formula> photon;
    if (neutral) photon=sew_massive_photon(sm,field,boson);
    return {field,partner,boson,end(0),end(1),std::move(photon),nf,nv,exchange};
}
} // namespace

massive_current_formula sew_massive_current(const model& sm,const std::string& f,
                                            const std::string& boson) {
    return make_current(sm,f,f,boson,current_mode::decay);
}

massive_current_formula sew_massive_current(const model& sm,const std::string& f,
                                            const std::string& g,const std::string& boson) {
    return make_current(sm,f,g,boson,current_mode::decay);
}

massive_current_formula sew_massive_exchange(const model& sm,const std::string& f,
                                             const std::string& boson) {
    return make_current(sm,f,f,boson,current_mode::neutral_exchange);
}
massive_current_formula pair_detail::transfer_vertex(const model& sm,const std::string& field,
                                                     const std::string& partner,const std::string& boson,
                                                     bool longitudinal,bool gluon) {
    return make_current(sm,field,partner,boson,longitudinal?current_mode::charged_divergence:
                                                    current_mode::charged_exchange,gluon);
}
} // namespace hepcat::sm_loop
