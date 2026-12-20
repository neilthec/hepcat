#include "sm_dipoles.hpp"
#include "sm_gluon_loop.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
namespace d=hepcat::sm_loop::dipoles;
using namespace hepcat::loop_sewing::integral;
using d::parton;
using d::splitting;
using hepcat::sm_loop::massless_vertex;
using hepcat::sm_loop::subtracted_current;

const real pi=std::acos(-1.L), cf=4.L/3, ca=3, alpha=.118L;
void check(bool ok, const char* what) { if (!ok) throw std::runtime_error(what); }
void close(complex a, complex b, real tol=1.e-11L) {
    if (!(std::abs(a-b)<=tol*std::max(1.L,std::abs(b)))) {
        std::cerr<<"Expected "<<b<<", obtained "<<a<<", error "<<std::abs(a-b)<<"\n";
        throw std::runtime_error("Dipole comparison failed");
    }
}
template<class F> void rejects(F f) {
    try { f(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("Invalid dipole data silently accepted");
}

// Invert the map in a unit-mass frame. This supplies both singular limits
// and a known unit polarization, independent of the production map.
const dyad p=momentum(.5L,0,0,.5L), k=momentum(.5L,0,0,-.5L);
std::array<dyad,3> event(real y, real z, real phi) {
    const real w=1-z, r=std::sqrt(y*z*w);
    const auto t=momentum(0,std::cos(phi),std::sin(phi),0);
    dyad a,b,c;
    for (unsigned n=0;n<4;++n) {
        a[n]=z*p[n]+y*w*k[n]+r*t[n];
        b[n]=w*p[n]+y*z*k[n]-r*t[n];
        c[n]=(1-y)*k[n];
    }
    return {a,b,c};
}

void quark_check(real y, real z, real tolerance) {
    const auto [q,g,r]=event(y,z,.31L);
    const auto m=d::map(q,g,r);
    close(m.y,y);
    close(m.zi,z);
    close(m.zj,1-z);
    for (unsigned a=0;a<4;++a) {
        close(m.parent[a],p[a]);
        close(m.spectator[a],k[a]);
        close(m.parent[a]+m.spectator[a],q[a]+g[a]+r[a]);
    }
    // The vector current has no gg Born matrix element. There are two
    // active dipoles, with opposite quark order in the real state.
    unsigned active=0;
    const auto sum=d::subtractor({{parton::gluon,0,g},{parton::quark,1,q},
                                  {parton::antiquark,1,r}},alpha,
        [&](const d::channel& c)->d::correlations {
            check(c.reduced.size()==2 && c.ii!=c.kk,"Bad reduced event");
            if (c.type==splitting::qqbar) return {0,0};
            check(c.type==splitting::qg && c.reduced.at(c.ii).type!=parton::gluon,
                  "Incorrect quark recombination");
            ++active;
            return {-cf,std::nullopt};
        });
    check(active==2,"Incorrect number of active dipoles");
    const real x1=z+y*(1-z), x2=1-y;
    // Use the invariants directly to avoid losing y in 1 - (1 - y).
    const auto matrix=(x1*x1+x2*x2)/((1-z)*(1-y)*y);
    close(matrix-sum/(8*pi*alpha*cf),subtracted_current(x1,x2),tolerance);
    close(d::local(splitting::qg,m,alpha,-cf)*y/(8*pi*alpha*cf),
          2/(1-z+y*z)-1-z);
}

void gluon_check(real phi) {
    const real z=.31L, y=1.e-13L, u=1/std::sqrt(2.L);
    const auto [i,j,s]=event(y,z,phi);
    const auto m=d::map(i,j,s);
    const auto plus=momentum(0,u,complex(0,u),0), minus=momentum(0,u,complex(0,-u),0);
    close(inner(m.parent,m.polarization),0,1.e-9L);
    close(inner(m.spectator,m.polarization),0,1.e-9L);
    close(inner(m.polarization,m.polarization),-1);
    // The helicity interference is complex. Probe different azimuths and
    // compare the limiting kernels with the two sewn daughter-helicity cuts.
    const real b=-2.4L;
    const complex mixed(-.21L,.37L), phase=std::polar(1.L,phi);
    const real linear=d::linear_color(m,plus,minus,b,mixed);
    close(linear,b/2+std::real(phase*phase*mixed));
    const auto cut=hepcat::sm_loop::transverse_gluon_cut(z,phase);
    for (auto type:{splitting::gg,splitting::qqbar}) {
        const auto& density=type==splitting::gg?cut.gg:cut.qqbar;
        const auto term=d::local(type,m,alpha,b,linear);
        close(-term*y*ca/(8*pi*alpha),density.diagonal*b+2*std::real(density.plus_minus*mixed));
        close(d::local(type,d::map(j,i,s),alpha,b,linear),term);
        rejects([&]{d::local(type,m,alpha,b);});
    }
}

void many_leg_check() {
    // A product of two color singlets. All four cross correlations vanish,
    // but each intra-pair log has its own invariant.
    const auto q=parton::quark, r=parton::antiquark;
    const std::vector<parton> legs={q,r,q,r};
    std::vector<d::pair> pairs={{0,1,2,-cf},{0,2,1,0},{0,3,4,0},
                                {1,2,3,0},{1,3,7,0},{2,3,5,-cf}};
    const auto x=d::integrated(legs,pairs,1,7), v=d::virtual_poles(legs,pairs,1,7);
    close(x.double_pole,4*cf);
    close(x.single_pole,cf*(6+2*std::log(49.L/10)));
    close(x.double_pole,-v.double_pole);
    close(x.single_pole,-v.single_pole);
    pairs.back().color=cf;
    rejects([&]{d::integrated(legs,pairs,1,7);});
    pairs.back()=pairs.front();
    rejects([&]{d::integrated(legs,pairs,1,7);});
    pairs.pop_back();
    rejects([&]{d::integrated(legs,pairs,1,7);});

    const auto g=parton::gluon;
    const auto [a,b,c]=event(.31L,.58L,.67L);
    const std::vector<d::leg> particles={{g,0,a},{q,1,b},{r,2,c},{g,0,p}};
    unsigned qg=0, gg=0;
    d::subtractor(particles,alpha,[&](const d::channel& channel)->d::correlations {
        check(channel.type!=splitting::qqbar,"Merged unlike flavors");
        if (channel.type==splitting::qg) ++qg;
        else ++gg;
        check(channel.reduced.at(channel.kk).p==channel.momenta.spectator &&
              channel.reduced.at(channel.ii).p==channel.momenta.parent,
              "Incorrect indexing after recombination");
        return {-1,-.5L};
    });
    check(qg==8 && gg==2,"Wrong splitting count");
}

void integrated_check() {
    for (const real l:{-1.L,0.L,2.5L}) {
        const auto x=d::integrated({parton::quark,parton::antiquark},
                                    {{0,1,1,-cf}},1,std::exp(l));
        const auto v=massless_vertex(l);
        close(x.double_pole,-cf*v.double_pole);
        close(x.single_pole,-cf*v.single_pole);
        close(x.finite+cf*v.finite,2*cf);
    }
    // Gluon pair including the one-half identical gluon weight and nf channels.
    for (unsigned nf:{0u,4u,6u}) for (unsigned nc:{2u,3u,5u}) {
        const auto x=d::integrated({parton::gluon,parton::gluon},
                                    {{0,1,3,-real(nc)}},1,3,nf,nc);
        close(x.double_pole,2*nc);
        close(x.single_pole,(11.L*nc-2.L*nf)/3);
        close(x.finite,(100.L*nc-16.L*nf)/9-pi*pi*nc);
        const auto cut=hepcat::sm_loop::integrated_gluon_cut(nf,nc);
        close(x.finite,-2*(cut.zeroth+cut.first)-pi*pi*nc);
    }
    const auto symbolic=d::integrated_formula({parton::quark,parton::antiquark,parton::gluon});
    check(symbolic.double_pole.str().find("B12")!=std::string::npos &&
          symbolic.single_pole.mathematica().find("Log")!=std::string::npos &&
          symbolic.finite.latex().size()>30,"Missing exact integrated coefficients");
    for (auto type:{splitting::qg,splitting::gg,splitting::qqbar}) {
        const auto f=d::local_formula(type);
        check((f.str().find("Blinear")!=std::string::npos)==(type!=splitting::qg),
              "Missing transverse term in symbolic dipole");
    }
    rejects([]{d::map(p,p,k);});
    rejects([]{d::map(p,k,momentum(2,1,0,0));});
}

void madloop(const char* name) {
    std::ifstream in(name);
    std::string line;
    check(bool(std::getline(in,line)),"Cannot read MadLoop report");
    if (!line.empty() && line.back()=='\r') line.pop_back();
    check(line==
        "s12,s13,s23,mu,alpha_s,born,raw_double,raw_single,raw_finite,double,single,finite",
        "Missing or incompatible MadLoop report");
    unsigned rows=0;
    real worst=0;
    const std::vector<parton> legs={parton::quark,parton::antiquark,parton::gluon};
    while (std::getline(in,line)) {
        if (line.empty()) continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream data(line);
        real a,b,c,mu,as,born,raw2,raw1,raw0,n2,n1,n0;
        check(bool(data>>a>>b>>c>>mu>>as>>born>>raw2>>raw1>>raw0>>n2>>n1>>n0),
              "Malformed MadLoop point");
        const std::vector<d::pair> pairs={{0,1,a,(ca/2-cf)*born},
                                         {0,2,b,-ca*born/2},{1,2,c,-ca*born/2}};
        const auto x=d::integrated(legs,pairs,born,mu*mu);
        const auto v=d::virtual_poles(legs,pairs,born,mu*mu);
        close(v.double_pole,-(2*cf+ca)*born);
        const auto probe=[&](real value,real reference) {
            const real residual=std::abs(value/reference-1);
            check(std::isfinite(residual) && residual<1.e-8L,"MadLoop pole mismatch");
            worst=std::max(worst,residual);
        };
        for (auto q:{v.double_pole,-x.double_pole}) {
            probe(q*as/(2*pi),raw2);
            probe(q/born,n2);
        }
        for (auto q:{v.single_pole,-x.single_pole}) {
            probe(q*as/(2*pi),raw1);
            probe(q/born,n1);
        }
        ++rows;
    }
    check(rows==9,"Expected the nine MadLoop reference values");
    std::cout<<"MadLoop qqbar g interference and integrated subtraction, "<<rows
             <<" rows, worst relative pole residual "<<worst<<'\n';
}
} // namespace

int main(int argc, char** argv) try {
    quark_check(.13L,.72L,1.e-12L);
    quark_check(.54L,.19L,1.e-12L);
    quark_check(1.e-5L,.28L,2.e-8L);
    quark_check(1.e-4L,.9997L,2.e-7L);
    for (real phi:{0.L,.23L,1.18L,2.35L}) gluon_check(phi);
    many_leg_check();
    integrated_check();
    if (argc>1) madloop(argv[1]);
    std::cout<<"Massless final-state dipoles passed\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
