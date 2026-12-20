#include "sm-pair-weak-check.hpp"

namespace {
using products=weak_samples<weak_product_result>;

// Test the unintegrated determinant identity against the two spinor lines
// with the momenta still in place. No division by either inverse is used.
void unprojected(const model& sm,ew_inputs in) {
    using namespace pair_detail;
    using mat=dyad<R>;
    using ins=external_line<R>::insertion;
    error worst;
    unsigned count=0;
    const R beam_mass=in.masses[6];
    for (std::string field:{"b","t"}) for (R me:{beam_mass,35.L}) {
        in.masses[6]=me;
        Algebra a(&sm.algebra());
        validation::parameters values;
        for (auto [name,v]:symbolic::bindings(sm,in)) values[name]=v;
        const auto k=make_two_mass_photon(sm,"e",field,250000,in);
        const auto paths=weak_cycles(sm,"e",field,a,k,[&](Id id) {
            return validation::evaluate_scalar(a,id,values).real();
        });
        for (int j=0;j<16;++j) {
            spins h;
            for (unsigned i=0;i<4;++i) h[i]=j&(8>>i)?1:-1;
            const virtual_spin<R> v(k,.3L,h);
            for (auto& c:paths) for (const mat q:{mat{170,-58,39,-113},mat{-77,40,40,35},v.p}) {
                const auto r=v.p-q,l=c.crossed?v.Q-q:v.P+q;
                const auto u=r.a*r.d-r.b*r.c-c.upper_mass*c.upper_mass;
                const auto d=l.a*l.d-l.b*l.c-c.lower_mass*c.lower_mass;
                auto attach=[&](int i,auto join) {
                    const auto& w=c.links[i];
                    auto term=[&](mat x,mat y) {
                        return join(ins{x,{w.upper.l,w.upper.r},w.scalar},
                                    ins{y,{w.lower.l,w.lower.r},w.scalar});
                    };
                    if (w.scalar) return -term({1,0,0,1},{1,0,0,1});
                    const mat t=i?v.L-q:q;
                    return pair_detail::trace<R>(term)-term(t,t)/w.mass2;
                };
                const auto raw=attach(0,[&](ins A,ins B) {
                    return attach(1,[&](ins C,ins D) {
                        return v.initial.join(C,A,r,1,c.upper_mass)*
                               v.final.join(c.crossed?B:D,c.crossed?D:B,l,1,c.lower_mass);
                    });
                });
                R sum=0,norm=0;
                for (unsigned i=0;i<4;++i) {
                    const R x=c.coefficient(v,i,1,q,1,q)*(i&1?u:1)*(i&2?d:1);
                    norm+=std::abs(x);
                    sum+=x;
                }
                worst.add(sum,raw,1+norm,5.e-11L,"Unintegrated product "+field);
                ++count;
            }
        }
    }
    std::cout<<count<<" unintegrated two-line identities. Max scaled error "<<worst.worst<<std::endl;
}

void conventional_products(products& suite,const std::string& dir) {
    std::set<std::tuple<std::string,std::string,R,R,R,spins>> seen;
    error pole,finite;
    R abs_uv=0,abs_finite=0;
    rows(dir+"/reference.csv",[&](auto& row,const auto& line) {
        std::string sector,field;
        R m,E,z;
        spins h;
        row>>sector>>field>>m>>E>>z>>h[0]>>h[1]>>h[2]>>h[3];
        require(bool(row) && (sector=="charged" || sector=="neutral") &&
                seen.emplace(sector,field,m,E,z,h).second,line);
        const auto x=suite.get(field,m,E,z).helicity(h);
        const auto& v=sector=="charged"?x.charged:x.neutral;
        for (auto& y:{v.upper,v.lower,v.both}) {
            R p,re,im;
            row>>p>>re>>im;
            require(bool(row),line);
            pole.add(y.uv,p,std::max(1.e-7L,std::abs(p)),2.e-9L,line);
            finite.add(y.finite,{re,im},std::max(1.e-7L,std::abs(C(re,im))),2.e-9L,line);
            abs_uv=std::max(abs_uv,std::abs(y.uv-p));
            abs_finite=std::max(abs_finite,std::abs(y.finite-C(re,im)));
            require(std::abs(y.ir)<1.e-14L,line);
        }
    });
    require(seen.size()==384 && suite.seen.size()==12,"Incomplete product check");
    std::cout<<"384 signed rows, three cancellations each. Max absolute UV and finite differences "
             <<abs_uv<<" "<<abs_finite<<". Scaled "<<pole.worst<<" "<<finite.worst<<std::endl;
}

void absorptive(products& suite,const std::string& dir) {
    std::set<std::tuple<std::string,std::string,R,R>> seen;
    error born,cut,projected,difference;
    rows(dir+"/cut.csv",[&](auto& row,const auto& line) {
        std::string sector,channel;
        R E,z,B,full,box,lower;
        row>>sector>>channel>>E>>z>>B>>full>>box>>lower;
        require(bool(row) && (channel=="em" || channel=="eb") &&
                (sector=="charged" || sector=="neutral") &&
                seen.emplace(sector,channel,E,z).second,line);
        const auto& p=suite.get(channel.substr(1),suite.in.masses[6],E,z);
        const auto& v=sector=="charged"?p.charged:p.neutral;
        born.add(p.born,B,B,2.e-11L,line);
        projected.add(v.four.finite.imag(),box,B,2.e-11L,line);
        cut.add(v.total.finite.imag(),full,B,2.e-10L,line);
        difference.add((v.upper+v.lower+v.both).finite.imag(),lower,B,2.e-10L,line);
    });
    require(seen.size()==8,"Incomplete physical cuts");
    std::cout<<"Eight cuts. Max differences / Born for tree, MadLoop, MG trees and difference "
             <<born.worst<<" "<<projected.worst<<" "<<cut.worst<<" "<<difference.worst<<std::endl;
}

void scales(const model& sm,ew_inputs in) {
    auto shifted=in;
    shifted.scale*=2;
    error scale;
    for (std::string channel:{"et","eb","mu","lc","ls","md","ml","le","em"}) {
        const auto beam=channel.substr(0,1),field=channel.substr(1);
        const auto x=weak_box_pair(sm,beam,field,in).products(250000,-.3L);
        const auto y=weak_box_pair(sm,beam,field,shifted).products(250000,-.3L);
        for (unsigned i=0;i<16;++i) {
            const auto& a=x.amplitudes[i];
            const auto& b=y.amplitudes[i];
            for (auto part:{&weak_product_terms::four,&weak_product_terms::upper,
                            &weak_product_terms::lower,&weak_product_terms::both,&weak_product_terms::total}) {
                auto check=[&](const ct_value& u,const ct_value& v) {
                    scale.add(v.uv,u.uv,1,1.e-12L,channel);
                    scale.add(v.finite-u.finite,std::log(4.L)*u.uv,1,2.e-10L,channel);
                };
                check(a.neutral.*part,b.neutral.*part);
                check(a.charged.*part,b.charged.*part);
            }
        }
    }
    std::cout<<"Nine channels with doubled scale. Max absolute residual "<<scale.worst<<std::endl;
}

void replay(products& suite) {
    error worst;
    for (std::string field:{"t","b","m"}) for (int j=0;j<16;++j) {
        spins h;
        for (unsigned i=0;i<4;++i) h[i]=j&(8>>i)?1:-1;
        const auto formula=sew_pair_weak_products(suite.sm,"e",field,h);
        for (R m:{suite.in.masses[6],35.L}) {
            auto in=suite.in;
            in.masses[6]=m;
            const R E=500,z=.3L;
            const auto x=suite.get(field,m,E,z).helicity(h);
            for (bool uv:{false,true}) replay_moments(suite.sm,in,field,E,z,uv,worst,[&](auto check) {
                auto test=[&](const auto& e,const auto& y) {
                    auto part=[&](const ct_value& v){return uv?v.uv:v.finite;};
                    check(e.upper,part(y.upper));
                    check(e.lower,part(y.lower));
                    check(e.both,part(y.both));
                    check(e.total,part(y.total));
                };
                test(formula.neutral,x.neutral);
                test(formula.charged,x.charged);
                check(formula.loop.total,uv?x.loop.total.uv:x.loop.total.finite);
            });
        }
    }
    std::cout<<"96 symbolic helicity checks, UV and finite parts. Max scaled residual "
             <<worst.worst<<std::endl;
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==4,"Supply model, Feynman and cut directories");
    const model sm(argv[1],1,"SM",4);
    products suite(sm);
    std::cout<<std::setprecision(10);
    unprojected(sm,suite.in);
    conventional_products(suite,argv[2]);
    absorptive(suite,argv[3]);
    scales(sm,suite.in);
    replay(suite);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
