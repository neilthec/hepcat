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

const auto m=poly::atom(9),M=poly::atom(10),c=poly::atom(11);
const auto B=poly::atom(12),K=poly::atom(13),A=poly::atom(14);
const auto kp=(k2+M*M-m1-poly::atom(1))/2,kq=(k2+m*m-m2-poly::atom(2))/2;
const chain k("k"),p("p"),q("q"),a("a"),one("");
poly dot(char i,char j) {
    if (j<i) std::swap(i,j);
    if (i=='a') {
        require(j!='a',"Two external insertions");
        return j=='k'?K:j=='q'?B:A;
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
// The ordered words contain at most k times (k,a). The simplex
// shift is x p + y q. Store each master contribution to 1, k and
// the symmetric product kk directly. A cancelled denominator removes
// a corner, so its parameter vanishes before integration.
struct components {
    poly scalar,p,q,pp,pq,qq,metric;
};
using moments=std::map<unsigned,components>;
std::array<moments,8> simplex() {
    const auto invD=poly::atom(6,-1);
    std::array<moments,8> table;
    // The trace of kk is k²=d0+m0. This determines the metric
    // coefficient without projecting along either external momentum.
    auto& t=table[0];
    t[0].scalar=1;
    t[14].p=1;
    t[15].q=1;
    t[16].pp=1;
    t[17].pq=1;
    t[18].qq=1;
    t[10].metric=invD;
    t[0].metric=m0*invD;
    t[16].metric=(-1)*M*M*invD;
    t[17].metric=(-2)*c*invD;
    t[18].metric=(-1)*m*m*invD;
    // For a pinched triangle the origin and difference of the two
    // surviving corners give the constant and linear bubble shifts.
    const std::array<poly,3> mass{m0,m1,m2};
    for (int i=0;i<3;++i) {
        const int x=i==1,y=i==2;
        table[7^(1<<i)][i+1]={1,x,y,x,0,y,mass[i]*invD};
        for (int j=i+1;j<3;++j) {
            const int dx=(j==1)-x,dy=(j==2)-y;
            const auto gap=i?s:j==1?M*M:m*m;
            auto& b=table[7^(1<<i)^(1<<j)];
            const int slot=i?10:j==1?4:7;
            b[slot]={1,x,y,x,0,y,mass[i]*invD};
            b[slot+1]={0,dx,dy,2*x*dx,x*dy+y*dx,2*y*dy,0};
            b[slot+2]={0,0,0,dx*dx,dx*dy,dy*dy,(-1)*gap*invD};
            b[j+1].metric=invD;
        }
    }
    return table;
}

// The independent vector structures are the spinor insertion a,
// (p,a) and (p-q,a). Keep the last one for a nonconserved second end.
// No projection divides by p²q²-(p,q)² or by the transfer invariant.
using projection=std::array<std::array<basis,3>,2>;
projection project(const chain& x,bool scalar) {
    static const auto table=simplex();
    ordered o;
    for (const auto& [w,t]:x.entries) o.sort(w,0,t);
    projection out;
    for (int j=0;j<2;++j) for (const auto& [w,t]:o.terms[j]) {
        for (const auto& [exp,coeff]:t.terms) {
            auto e=exp;
            unsigned mask=0;
            for (int r=0;r<3;++r) {
                require(e[r]==0 || e[r]==1,"Unreduced pinched numerator");
                if (e[r]) mask|=1u<<r;
                e[r]=0;
            }
            const int qa=e[12],ka=e[13],pa=e[14];
            require(qa+ka+pa+(w=="a" || w=="ak")==!scalar,"Lost a polarization end");
            e[12]=e[13]=e[14]=0;
            poly weight;
            weight.add(e,coeff);
            for (const auto& row:table[mask]) {
                const auto& r=row.second;
                auto add=[&](int flip,int slot,const poly& v) {
                    if (v.terms.empty()) return;
                    auto& target=out[flip][slot][row.first];
                    target=target+weight*v;
                };
                if (w=="a") add(j,0,r.scalar);
                else if (w=="ak") {
                    add(1-j,0,M*r.p);
                    add(j,0,(-1)*m*r.q);
                    add(j,1,2*r.q);
                    add(j,2,(-2)*r.q);
                } else if (w.empty()) {
                    add(j,!scalar,ka?r.p+r.q:r.scalar);
                    if (ka || qa) add(j,2,(-1)*(ka?r.q:r.scalar));
                } else {
                    require(w=="k","Unreduced open word");
                    if (ka) {
                        add(j,0,r.metric);
                        add(j,1,m*(r.pq+r.qq));
                        add(1-j,1,M*(r.pp+r.pq));
                        add(j,2,(-1)*m*r.qq);
                        add(1-j,2,(-1)*M*r.pq);
                    } else {
                        add(j,!scalar,m*r.q);
                        add(1-j,!scalar,M*r.p);
                        if (qa) {
                            add(j,2,(-1)*m*r.q);
                            add(1-j,2,(-1)*M*r.p);
                        }
                    }
                }
            }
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
    std::array<std::array<Id,3>,2> sum;
    bool scalar;

    assemble(const model& sm,const std::string& f,const std::string& g,bool h)
      : a(&sm.algebra()),d(sm,a),zero(a.integer(0)),inv(a.atom("LoopS")),
        masses{d.mass(f),d.mass(g)},scalar(h) {
            for (auto& row:sum) row.fill(zero);
        }

    // Cache only basis reductions that do not depend on a mass, a
    // coupling or even a model. The key records the spin products.
    template<typename Build>
    void append(unsigned key,Build build,Id u,Id v,Id w,pair weights) {
        if (weights[0]==zero && weights[1]==zero) return;
        static thread_local std::map<unsigned,projection> cache;
        const auto code=key*2+scalar;
        if (!cache.count(code)) cache.emplace(code,project(build(),scalar));
        const auto& terms=cache.at(code);
        for (int flip=0;flip<2;++flip) for (int slot=0;slot<3;++slot) {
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
        massive_end result{born,expr(ar.mul({norm,graph.sum[j][0]})),
                            expr(ar.mul({norm,graph.sum[j][1]})),expr(ct),std::nullopt};
        if (mode==current_mode::charged_exchange)
            result.displacement=expr(ar.mul({norm,graph.sum[j][2]}));
        return result;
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
