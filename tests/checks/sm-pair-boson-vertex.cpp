#include "sm-pair-weak-check.hpp"
#include "sm_pair_boson_vertex.hpp"
#include "sm_pair_boson_vertex_kernel.hpp"

namespace {
using samples=weak_samples<boson_vertex_result,boson_vertex_pair>;
using mat=pair_detail::dyad<R>;
using path=pair_detail::boson_path<R>;
using state=pair_detail::virtual_spin<R>;

// Evaluate the defining massive spin sums before moving either
// momentum through the fermion. No integral coefficients are involved.
R original(const path& c,const state& v,mat k) {
    const auto center=c.exchange(v);
    const auto& f=c.incident?v.initial:v.final;
    const auto L=(c.incident?v.p-v.L:v.Q)-k,Rm=(c.incident?v.p:v.P)-k;
    const auto S=center.full;
    const mat unit{1,0,0,1};
    auto dot=state::dot;
    auto join=[&](mat X,mat Y) {
        return f.join({X,{c.left.l,c.left.r},c.left_scalar},
                      {Y,{c.right.l,c.right.r},c.right_scalar},k,1,c.mass);
    };
    auto close=[&](mat x,mat y) {
        return join(x-(dot(x,L)/c.A)*L,y-(dot(y,Rm)/c.B)*Rm);
    };
    if (c.left_scalar && c.right_scalar) return center.scalar*join(unit,unit);
    if (c.left_scalar) return join(unit,S-(dot(S,Rm)/c.B)*Rm);
    if (c.right_scalar) return join(S-(dot(S,L)/c.A)*L,unit);
    return (center.scalar+dot(L+Rm,S))*pair_detail::trace<R>(close)
            +close(L-2*Rm,S)+close(S,Rm-2*L);
}

void determinants(const model& sm,ew_inputs in) {
    error residual,orientation;
    int count=0;
    const R physical=in.masses[6];
    for (std::string field:{"t","b","m"}) for (R mass:{physical,35.L}) {
        in.masses[6]=mass;
        Algebra a(&sm.algebra());
        validation::parameters values;
        for (auto [name,x]:symbolic::bindings(sm,in)) values[name]=x;
        const auto k=make_two_mass_photon(sm,"e",field,250000,in);
        const auto paths=pair_detail::boson_paths<R>(sm,"e",field,a,[&](Id id){
            return validation::evaluate_scalar(a,id,values).real();
        });
        require(paths.size()==10,"Expected five boson pairs on each line");
        for (int j=0;j<16;++j) {
            spins h;
            for (unsigned i=0;i<4;++i) h[i]=j&(8>>i)?1:-1;
            const state v(k,.3L,h);
            for (const auto& c:paths) {
                const auto center=c.exchange(v);
                // For either orientation the discarded temporal product
                // is s/MZ^2 times its Z component. The photon has zero
                // temporal component in these kinematics.
                const R full=state::dot(center.full,v.L);
                const R dual=state::dot(center.dual,v.L);
                orientation.add(full,dual*(1-k.s/k.mz2),1+std::abs(full),
                                1.e-12L,"Spectator divergence "+field);
                const auto q=c.incident?v.p-v.L:v.Q,p=c.incident?v.p:v.P;
                for (const mat x:{mat{78,31,-63,21},mat{-17,121,121,55},q,p,mat{}}) {
                    auto det=[](mat a){return a.a*a.d-a.b*a.c;};
                    const R F=det(x)-c.mass*c.mass,L=det(q-x)-c.A,B=det(p-x)-c.B;
                    R value=0,norm=0;
                    for (unsigned mask=0;mask<=5;++mask) {
                        const auto z=c.coefficient(v,center,false,mask,1,x,1,x)
                            *(mask&1?F:1)*(mask&2?L:1)*(mask&4?B:1);
                        value+=z;
                        norm+=std::abs(z);
                    }
                    residual.add(value,original(c,v,x),1+norm,5.e-10L,"Boson determinant "+field);
                    ++count;
                }
            }
        }
    }
    std::cout<<count<<" spinor determinant checks, max scaled error "<<residual.worst
             <<", spectator orientation "<<orientation.worst<<std::endl;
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
            for (const auto& part:{v.projected,v.continued}) {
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
    std::cout<<seen.size()<<" signed Feynman rows for both lines dual and continued. "
             <<"Max absolute UV and complex differences "<<uv<<" "<<complex
             <<", scaled "<<pole.worst<<" "<<finite.worst<<std::endl;
}

void scale_test(const model& sm,ew_inputs in) {
    auto high=in;
    high.scale*=2;
    error diff;
    for (std::string channel:{"et","eb","mu","lc","ls","md","ml","le","em"}) {
        const auto beam=channel.substr(0,1),field=channel.substr(1);
        const auto x=boson_vertex_pair(sm,beam,field,in).evaluate(250000,-.3L);
        const auto y=boson_vertex_pair(sm,beam,field,high).evaluate(250000,-.3L);
        for (unsigned i=0;i<16;++i) {
            const auto& a=x.amplitudes[i];
            const auto& b=y.amplitudes[i];
            for (auto part:{&boson_vertex_terms::projected,&boson_vertex_terms::total,
                            &boson_vertex_terms::continued}) {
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
        const auto formula=sew_pair_boson_vertices(suite.sm,"e",field,h);
        for (R m:{suite.in.masses[6],35.L}) {
            auto in=suite.in;
            in.masses[6]=m;
            const R E=500,z=.3L;
            const auto x=suite.get(field,m,E,z).helicity(h);
            for (bool uv:{false,true}) replay_moments(suite.sm,in,field,E,z,uv,worst,[&](auto check) {
                auto test=[&](const auto& e,const auto& y) {
                    auto part=[&](const ct_value& v){return uv?v.uv:v.finite;};
                    check(e.projected,part(y.projected));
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
    const boson_vertex_pair pair(sm,"e","t",in);
    reject([&]{boson_vertex_pair(sm,"e","e",in);});
    reject([&]{boson_vertex_pair(sm,"u","t",in);});
    reject([&]{pair.evaluate(250000,1);});
    reject([&]{pair.evaluate(100,0);});
    reject([&]{sew_pair_boson_vertices(sm,"e","t",{1,-1,0,1});});
    reject([&]{boson_vertex_result{}.helicity({1,-1,1,0});});
    determinants(sm,suite.in);
    conventional(suite,argv[2]);
    vertex_madloop(suite,argv[3],false);
    vertex_madloop(suite,argv[3],true);
    scale_test(sm,suite.in);
    replay(suite);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
