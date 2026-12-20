#include "sm-pair-weak-check.hpp"
#include "sm_pair_weak_vertex.hpp"
#include "sm_pair_weak_vertex_kernel.hpp"

namespace {
using samples=weak_samples<weak_vertex_result,weak_vertex_pair>;
using mat=pair_detail::dyad<R>;
using path=pair_detail::vertex_path<R>;
using state=pair_detail::virtual_spin<R>;

// Insert the original three momenta without a single determinant
// reduction. Sum both internal chiralities explicitly at each end.
R original(const path& c,const state& v,mat k,mat r,mat t) {
    const auto center=c.exchange(v);
    const auto& f=c.incident?v.initial:v.final;
    const auto g=[&](int i){return i?c.outer.r:c.outer.l;};
    const mat unit{1,0,0,1},m=c.mass*unit;
    auto join=[&](mat X,mat Y) {
        R value=0;
        for (int i:{0,1}) for (int j:{0,1}) {
            const int a=i^c.scalar,b=j^c.scalar;
            for (int x:{0,1}) for (int y:{0,1}) {
                const auto left=a==x?r.at(1-a):m;
                const auto right=y==b?t.at(1-b):m;
                const auto mid=x==y?center.raw[x]:center.raw_scalar[x]*unit;
                const auto product=X.at(i)*left*mid*right*Y.at(b);
                value+=g(i)*g(b)*f.sandwich(i,j,product);
            }
        }
        return value;
    };
    if (c.scalar) return -join(unit,unit);
    return pair_detail::trace<R>(join)-join(k,k)/c.boson2;
}

void determinants(const model& sm,ew_inputs in) {
    error residual;
    int count=0;
    const R physical=in.masses[6];
    for (std::string field:{"t","b","m"}) for (R mass:{physical,35.L}) {
        in.masses[6]=mass;
        Algebra a(&sm.algebra());
        validation::parameters values;
        for (auto [name,x]:symbolic::bindings(sm,in)) values[name]=x;
        const auto k=make_two_mass_photon(sm,"e",field,250000,in);
        const auto paths=pair_detail::vertex_paths<R>(sm,"e",field,a,[&](Id id){
            return validation::evaluate_scalar(a,id,values).real();
        });
        require(paths.size()==6,"Expected three outer exchanges on each line");
        for (int j=0;j<16;++j) {
            spins h;
            for (unsigned i=0;i<4;++i) h[i]=j&(8>>i)?1:-1;
            const state v(k,.3L,h);
            for (const auto& c:paths) {
                const auto& f=c.incident?v.initial:v.final;
                const auto center=c.exchange(v);
                const auto q=c.incident?v.p-v.L:v.Q,p=c.incident?v.p:v.P;
                for (const mat x:{mat{78,31,-63,21},mat{-17,121,121,55},q,p,mat{}}) {
                    const mat r=q-x,t=p-x;
                    const R d=r.a*r.d-r.b*r.c-c.mass*c.mass;
                    const R e=t.a*t.d-t.b*t.c-c.mass*c.mass;
                    R value=0,norm=0;
                    for (unsigned mask=0;mask<=3;++mask) {
                        const auto z=c.coefficient(f,center,mask,1,r,1,t)
                            *(mask&1?d:1)*(mask&2?e:1);
                        value+=z;
                        norm+=std::abs(z);
                    }
                    residual.add(value,original(c,v,x,r,t),1+norm,5.e-10L,"Vertex determinant "+field);
                    ++count;
                }
            }
        }
    }
    std::cout<<count<<" spinor determinant checks, max scaled error "<<residual.worst<<std::endl;
}

void conventional(samples& suite,const std::string& directory) {
    std::set<std::tuple<std::string,std::string,R,R,R,spins>> seen;
    error pole,finite;
    R uv=0,complex=0;
    rows(directory+"/reference.csv",[&](auto& row,const auto& line) {
        std::string sector,field;
        R m,E,z;
        spins h;
        row>>sector>>field>>m>>E>>z>>h[0]>>h[1]>>h[2]>>h[3];
        require(bool(row) && (sector=="charged" || sector=="neutral") &&
                seen.emplace(sector,field,m,E,z,h).second,line);
        auto spin=suite.get(field,m,E,z).helicity(h);
        for (const auto& leg:{spin.initial,spin.final}) {
            const auto& v=sector=="charged"?leg.charged:leg.neutral;
            for (const auto& part:{v.projected,v.total}) {
                R p,re,im;
                row>>p>>re>>im;
                require(bool(row),line);
                pole.add(part.uv,p,std::max(1.e-7L,std::abs(p)),2.e-9L,line);
                finite.add(part.finite,{re,im},std::max(1.e-7L,std::abs(C(re,im))),2.e-9L,line);
                uv=std::max(uv,std::abs(part.uv-p));
                complex=std::max(complex,std::abs(part.finite-C(re,im)));
                require(std::abs(part.ir)<1.e-14L,line);
            }
        }
    });
    require(seen.size()==576 && suite.seen.size()==18,"Incomplete Feynman test");
    std::cout<<seen.size()<<" signed Feynman rows for both lines before and after cancellation. "
             <<"Max absolute UV and complex differences "<<uv<<" "<<complex
             <<", scaled "<<pole.worst<<" "<<finite.worst<<std::endl;
}

void angular(samples& suite,const std::string& directory) {
    std::set<std::tuple<std::string,std::string,R,R,R,spins>> seen;
    error diff;
    rows(directory+"/rational.csv",[&](auto& row,const auto& line) {
        std::string sector,field;
        R m,E,z;
        spins h;
        row>>sector>>field>>m>>E>>z>>h[0]>>h[1]>>h[2]>>h[3];
        require(bool(row) && (sector=="charged" || sector=="neutral") &&
                seen.emplace(sector,field,m,E,z,h).second,line);
        const auto spin=suite.get(field,m,E,z).helicity(h);
        for (const auto& leg:{spin.initial,spin.final}) {
            const auto& v=sector=="charged"?leg.charged:leg.neutral;
            R shift;
            row>>shift;
            require(bool(row),line);
            diff.add(v.rational.finite,shift,1,1.e-14L,line);
            diff.add(v.continued.finite,v.total.finite+shift,1,1.e-14L,line);
            require(v.continued.uv==v.total.uv && v.continued.ir==v.total.ir,line);
        }
    });
    require(seen.size()==576,"Incomplete angular comparison");
    std::cout<<seen.size()<<" finite angular checks on both lines. Max absolute residual "
             <<diff.worst<<std::endl;
}

void madloop(samples& suite,const std::string& directory,bool fixed) {
    std::set<std::tuple<std::string,std::string,R,R,spins>> seen;
    error born,pole,finite,imaginary;
    rows(directory+(fixed?"/helicity.csv":"/averaged.csv"),[&](auto& row,const auto& line) {
        R E,z,mu,B,P2,P1,V,I;
        std::string channel,sector;
        spins h{};
        row>>sector>>channel>>E>>z>>mu;
        if (fixed) for (auto& sign:h) row>>sign;
        row>>B>>P2>>P1>>V>>I;
        require(bool(row) && seen.emplace(sector,channel,E,z,h).second &&
            (sector=="neutral" || sector=="charged") && std::abs(mu-suite.in.scale)<1.e-10L,line);
        const auto f=channel.substr(1);
        const auto& x=suite.get(f,channel.front()=='x'?35.L:suite.in.masses[6],E,z);
        const bool n=sector=="neutral";
        R tree=x.born;
        auto v=(n?x.neutral:x.charged).projected;
        if (fixed) {
            const auto amp=x.helicity(h);
            const R colors=std::abs(suite.sm.particle(f).color);
            tree=colors*amp.born*amp.born;
            v=(2*colors*amp.born)*(n?amp.neutral:amp.charged).projected;
        }
        born.add(tree,B,x.born,2.e-11L,line);
        pole.add(P2,0,x.born,1.e-12L,line);
        pole.add(v.uv+v.ir,P1,x.born,2.e-10L,line);
        finite.add(v.finite.real(),V,x.born,2.e-9L,line);
        imaginary.add(v.finite.imag(),I,x.born,2.e-9L,line);
    });
    require(seen.size()==(fixed?160:210),"Incomplete MadLoop comparison");
    std::cout<<seen.size()<<(fixed?" fixed":" averaged")<<" MadLoop comparisons. Max discrepancy / Born "
             <<"for Born, UV, finite, imaginary "<<born.worst<<" "<<pole.worst<<" "
             <<finite.worst<<" "<<imaginary.worst<<std::endl;
}

void scale_test(const model& sm,ew_inputs in) {
    auto high=in;
    high.scale*=2;
    error diff;
    for (std::string channel:{"et","eb","mu","lc","ls","md","ml","le","em"}) {
        const auto beam=channel.substr(0,1),field=channel.substr(1);
        const auto x=weak_vertex_pair(sm,beam,field,in).evaluate(250000,-.3L);
        const auto y=weak_vertex_pair(sm,beam,field,high).evaluate(250000,-.3L);
        for (unsigned i=0;i<16;++i) {
            const auto& a=x.amplitudes[i];
            const auto& b=y.amplitudes[i];
            for (auto part:{&weak_vertex_terms::projected,&weak_vertex_terms::first,
                            &weak_vertex_terms::second,&weak_vertex_terms::both,&weak_vertex_terms::total,
                            &weak_vertex_terms::continued}) {
                auto check=[&](const ct_value& u,const ct_value& v) {
                    diff.add(v.uv,u.uv,1,1.e-13L,channel);
                    diff.add(v.finite-u.finite,std::log(4.L)*u.uv,1,2.e-10L,channel);
                };
                check(a.incident.*part,b.incident.*part);
                check(a.outgoing.*part,b.outgoing.*part);
            }
        }
    }
    std::cout<<"Nine channels, doubled scale. Max absolute residual "<<diff.worst<<std::endl;
}

void replay(samples& suite) {
    error worst;
    for (std::string field:{"t","b","m"}) for (int j=0;j<16;++j) {
        spins h;
        for (unsigned i=0;i<4;++i) h[i]=j&(8>>i)?1:-1;
        const auto formula=sew_pair_weak_vertices(suite.sm,"e",field,h);
        for (R m:{suite.in.masses[6],35.L}) {
            auto in=suite.in;
            in.masses[6]=m;
            const R E=500,z=.3L;
            const auto x=suite.get(field,m,E,z).helicity(h);
            for (bool uv:{false,true}) replay_moments(suite.sm,in,field,E,z,uv,worst,[&](auto check) {
                auto test=[&](const auto& e,const auto& y) {
                    auto part=[&](const ct_value& v){return uv?v.uv:v.finite;};
                    check(e.projected,part(y.projected));
                    check(e.first,part(y.first));
                    check(e.second,part(y.second));
                    check(e.both,part(y.both));
                    check(e.total,part(y.total));
                    if (!uv) {
                        check(e.rational,y.rational.finite);
                        check(e.continued,y.continued.finite);
                    }
                };
                test(formula.incident,x.incident);
                test(formula.outgoing,x.outgoing);
                check(formula.neutral.total,uv?x.neutral.total.uv:x.neutral.total.finite);
                check(formula.charged.total,uv?x.charged.total.uv:x.charged.total.finite);
                check(formula.loop.total,uv?x.loop.total.uv:x.loop.total.finite);
            });
        }
    }
    std::cout<<"96 symbolic helicity checks for UV and finite terms. Max scaled difference "
             <<worst.worst<<std::endl;
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==4,"Supply the model and two independent reference directories");
    const model sm(argv[1],1,"SM",4);
    samples suite(sm);
    std::cout<<std::setprecision(10);
    auto reject=[](auto fn) {
        try {fn();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid weak vertex input was accepted");
    };
    const auto in=suite.in;
    const weak_vertex_pair pair(sm,"e","t",in);
    reject([&]{weak_vertex_pair(sm,"e","e",in);});
    reject([&]{weak_vertex_pair(sm,"u","t",in);});
    reject([&]{pair.evaluate(250000,1);});
    reject([&]{pair.evaluate(100,0);});
    reject([&]{sew_pair_weak_vertices(sm,"e","t",{1,-1,0,1});});
    reject([&]{weak_vertex_result{}.helicity({1,-1,1,0});});
    determinants(sm,suite.in);
    conventional(suite,argv[2]);
    angular(suite,argv[2]);
    madloop(suite,argv[3],false);
    madloop(suite,argv[3],true);
    scale_test(sm,suite.in);
    replay(suite);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
