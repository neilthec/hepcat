// Initial-state massless QCD subtraction. The fixture is an independent
// MG5 tree calculation and is used only after evaluating the spinor tree.
#include "sm_initial.hpp"
#include "sm_real_transition.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
using namespace hepcat::sm_loop;
using namespace hepcat::sm_loop::initial;
using hepcat::loop_sewing::integral::inner;
using hepcat::loop_sewing::integral::momentum;
constexpr auto q=parton::quark, qb=parton::antiquark, g=parton::gluon;
constexpr real cf=4.L/3, tr=.5L, nc=3;
const real pi=std::acos(-1.L);

void check(bool ok,const std::string& msg) { if (!ok) throw std::runtime_error(msg); }
void close(real a,real b,real tol,const std::string& msg) {
    if (!(std::abs(a-b)<=tol*std::max({1.L,std::abs(a),std::abs(b)}))) {
        std::cerr << msg << " got " << a << " expected " << b << " difference " << a-b << '\n';
        throw std::runtime_error(msg);
    }
}
void check_map(const channel& c) {
    dyad total{};
    const auto& e=c.reduced;
    for (unsigned i=0;i<e.colored.size();++i) {
        const auto& p=e.colored[i].p;
        close(std::abs(inner(p,p)),0,2e-8L,"massless reduced leg");
        for (unsigned a=0;a<4;++a) total[a]+=i<e.beams ? p[a] : -p[a];
    }
    for (const auto& p:e.colorless)
        for (unsigned a=0;a<4;++a) total[a]-=p[a];
    for (const auto& t:total) close(std::abs(t),0,3e-9L,"recoil conservation");
    const auto& m=c.momenta;
    close(std::abs(inner(m.polarization,m.parent)),0,3e-8L,"parent transversality");
    close(std::abs(inner(m.polarization,m.spectator)),0,3e-8L,"spectator transversality");
    close(inner(m.polarization,m.polarization).real(),-1,1e-8L,"normalization");
}

void drell_yan(const std::string& path) {
    std::ifstream input(path);
    std::string line;
    check(bool(std::getline(input,line)),"missing independent MadGraph table");
    unsigned count[2]={};
    real max_mg[2]={},max_finite[2]={},max_scaled[2]={};
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string name;
        real energy,mz,mw,alpha,as,cosine,mg;
        check(bool(row>>name>>energy>>mz>>mw>>alpha>>as>>cosine>>mg),"malformed MadGraph row");
        check(name=="uU" || name=="ug","unexpected incoming state");
        const bool ug=name=="ug";
        const real S=energy*energy,Q=mz*mz,x=Q/S,beam=energy/2,E=(S-Q)/(2*energy);
        const real c2=mw*mw/Q,s2=1-c2,v=1-8*s2/3;
        const real coupling=4*pi*alpha/(16*s2*c2)*(v*v+1);
        const real B=coupling*real_transition_born(Q,0,0).vector/(4*nc);
        const real a=energy*E*(1-cosine),b=energy*E*(1+cosine);
        const auto tree=ug ? real_transition(Q,0,0,-b,S) : real_transition(Q,0,0,-a,-b);
        close(tree.vector,tree.axial,1e-12L,"massless axial crossing");
        const real R=4*pi*as*coupling/(4*nc)*(ug ? -tr : cf)*tree.vector;
        const real px=E*std::sqrt(1-cosine*cosine);
        const event point{{{q,1,momentum(beam,0,0,beam)},
                           {ug ? g : qb,ug ? 0u : 1u,momentum(beam,0,0,-beam)},
                           {ug ? q : g,ug ? 1u : 0u,momentum(E,px,0,E*cosine)}},
                          2,{momentum(energy-E,-px,0,-E*cosine)}};
        unsigned found=0;
        const real D=subtractor(point,as,[&](const channel& ch)->dipoles::correlations {
            check_map(ch);
            check(ch.kind==topology::initial_initial,"wrong channel");
            close(ch.x,x,1e-11L,"Drell-Yan beam fraction");
            const auto& Z=ch.reduced.colorless[0];
            close(inner(Z,Z).real(),Q,1e-10L,"massive Z recoil");
            const auto& legs=ch.reduced.colored;
            if (legs[0].type==g && legs[1].type==g) return {0,0}; // no tree gg -> Z
            check(legs[0].type==q && legs[1].type==qb && legs[1].flavor==1,"wrong crossing");
            ++found;
            return {-cf*B,std::nullopt};
        });
        check(found==(ug ? 1u : 2u),"wrong number of Drell-Yan dipoles");
        const real exact=4*pi*as*coupling/nc*(ug ? 2*x+b/S : -4*cf);
        max_mg[ug]=std::max(max_mg[ug],std::abs(R/mg-1));
        max_finite[ug]=std::max(max_finite[ug],std::abs((R-D)/exact-1));
        max_scaled[ug]=std::max(max_scaled[ug],std::abs((R-D-exact)/R));
        ++count[ug];
    }
    for (unsigned i=0;i<2;++i) {
        std::cout << (i ? "ug" : "uU") << " points " << count[i] << " max relative error MG "
                  << max_mg[i] << ", local remainder " << max_finite[i] << ", scaled by real " << max_scaled[i] << '\n';
        check(count[i]>=31 && max_mg[i]<1e-8L && max_finite[i]<1e-4L && max_scaled[i]<1e-10L,"Drell-Yan test");
    }
}

void mixed_soft() {
    // Incoming q and outgoing q radiating a soft gluon. Only the sum
    // of the IF and FI soft pieces reconstructs the complete eikonal.
    const real as=.12L;
    const auto a=momentum(5,0,0,5),b=momentum(2,2,0,0);
    for (const auto t:{.19L,1.3L,1.9L}) {
        const real e=1e-8L;
        const auto j=momentum(e,0,e*std::sin(t),e*std::cos(t));
        const auto Z=momentum(8-e,-2,-e*std::sin(t),-e*std::cos(t));
        const event point{{{q,1,a},{q,1,b},{g,0,j}},1,{Z}};
        const auto d=subtractor(point,as,[](const channel& c)->dipoles::correlations {
            if (c.reduced.colored[0].type==g) return {0,0};
            return {-cf,std::nullopt};
        });
        const auto eikonal=8*pi*as*cf*inner(a,b).real()/(inner(a,j).real()*inner(b,j).real());
        close(d/eikonal,1,2e-8L,"IF+FI soft partition");
    }
    const auto w=pdf_weights({q,q},1,0,{{0,1,20,-cf}},1,20);
    close(w.final,-1.5L*cf,1e-13L,"final-state spectator insertion");
    close(w.other_beam,0,1e-13L,"colorless beam");
}

void crossings() {
    // q g -> q qbar q g g + colorless recoil. Probe all flavor transitions
    // with test correlations to isolate the operator from the Born model.
    const event in{{{q,1,momentum(5,0,0,5)}, {g,0,momentum(5,0,0,-5)},
                    {q,1,momentum(1,1,0,0)}, {qb,1,momentum(1,0,1,0)},
                    {g,0,momentum(1,-1,0,0)}, {g,0,momentum(1,0,.6L,.8L)},
                    {q,1,momentum(1,0,-1,0)}},
                   2,{momentum(5,0,-.6L,-.8L)}};
    bool seen[4][4]={};
    subtractor(in,.1L,[&](const channel& d)->dipoles::correlations {
        check_map(d);
        const auto& e=d.reduced;
        const auto& Z=e.colorless[0];
        close(inner(Z,Z).real(),24.L,1e-12L,"mixed-event recoil mass");
        const auto& m=d.momenta;
        close(m.sij,2*inner(in.colored[d.i].p,in.colored[d.j].p).real(),1e-13L,"crossed invariant");
        const bool beam=d.i<in.beams;
        const bool gluon=e.colored[d.ii].type==g;
        seen[int(d.kind)][int(d.type)]=true;
        if (beam && d.type==transition::gq)
            check(e.colored[d.ii].type!=in.colored[d.j].type &&
                  e.colored[d.ii].flavor==1,"quark crossing");
        if (!gluon) return {-1,std::nullopt};
        bool rejected=false;
        try { local(d,.1L,{-1,std::nullopt}); }
        catch (const std::invalid_argument&) { rejected=true; }
        check(rejected,"missing spin correlation accepted");
        if (!beam) return {-1,-.32L};
        const real t=1/std::sqrt(2.L);
        auto plus=momentum(0,t,complex(0,t),0), minus=momentum(0,t,complex(0,-t),0);
        const complex mixed(.3L,.2L);
        const auto l=dipoles::linear_color(m,plus,minus,-1,mixed);
        const auto h=dipoles::linear_color(m,plus,minus,-1,-mixed);
        close(l+h,-1,1e-13L,"azimuthal trace");
        for (unsigned a=0;a<4;++a) plus[a]+=complex(.12L,.3L)*m.parent[a];
        close(dipoles::linear_color(m,plus,minus,-1,mixed),l,1e-12L,"Ward shift");
        const auto avg=(local(d,.1L,{-1,l})+local(d,.1L,{-1,h}))/2;
        const real x=d.x,r=d.r,soft=d.kind==topology::initial_initial ? r : r+m.zi;
        const real splitting=d.type==transition::gg ? 2*nc*(1/soft-1+x*r+r/x)
                                                    : cf*(1+r*r)/x;
        close(avg,8*pi*.1L*splitting/(x*m.sij*nc),1e-12L,"spin-averaged gluon kernel");
        return {-1,l};
    });
    unsigned forms=0;
    for (auto k:{topology::initial_initial,topology::initial_final,
                 topology::final_initial,topology::final_final})
        for (auto t:{transition::qq,transition::qg,transition::gq,transition::gg}) {
            const bool allowed=k==topology::initial_initial || k==topology::initial_final ||
                               t!=transition::gq;
            check(seen[int(k)][int(t)]==allowed,"missing or redundant topology");
            if (!allowed) continue;
            const auto a=local_formula(k,t);
            check(!a.latex().empty() && !a.mathematica().empty(),"missing symbolic kernel");
            ++forms;
        }
    std::cout << forms << " recoil and flavor kernels, Ward shifts and circular spin traces passed\n";
}

// At fixed Q^2 and z=Q^2/s, integrate the known MSbar Drell-Yan
// coefficient functions against z^n. D1=[ln(1-z)/(1-z)]_+.
// qq: CF{(2*pi^2/3-8) delta+4(1+z^2)D1-2(1+z^2)ln z/(1-z)}+2 L Pqq
// qg: TR{(1-2z+2z^2)[ln((1-z)^2/z)+L]+(1+6z-7z^2)/2}.
// Keep D1 separate from the logarithmic plus distribution in Kbar.
real harmonic(unsigned n,unsigned power=1) {
    real s=0;
    for (unsigned i=1;i<=n;++i) s+=1.L/(power==1 ? i : i*i);
    return s;
}
real qq_moment(unsigned n,real L) {
    const auto D=[](unsigned p){return (std::pow(harmonic(p),2)+harmonic(p,2))/2;};
    return cf*(2*pi*pi/3-8 +4*(D(n)+D(n+2))
            +2*(pi*pi/3-harmonic(n,2)-harmonic(n+2,2))
            +2*L*(1.5L-harmonic(n)-harmonic(n+2)));
}
real qg_moment(unsigned n,real L) {
    const auto J=[&](unsigned p){return (L-2*harmonic(p+1)+1.L/(p+1))/(p+1);};
    return tr*(J(n)-2*J(n+1)+2*J(n+2)+.5L/(n+1)+3.L/(n+2)-3.5L/(n+3));
}
void moments() {
    const auto nodes=hepcat::loop_sewing::integral::unit_rule(64);
    for (const unsigned N:{2u,3u,5u}) for (const unsigned nf:{3u,5u}) {
        real number=0,quark=0,gluon=0;
        for (const auto& node:nodes) {
            const auto x=node.first,w=node.second;
            const auto P=[&](transition t,real y,real end){
                const auto k=pdf_kernels(t,x,nf,N).splitting;
                return k.regular*y+k.plus*(y-end)+k.delta*end;
            };
            number+=w*P(transition::qq,1,1);
            quark+=w*(P(transition::qq,x,1)+P(transition::qg,x,1));
            gluon+=w*(P(transition::gg,x,1)+2*nf*P(transition::gq,x,1));
        }
        close(number,0,1e-12L,"quark number sum rule");
        close(quark,0,1e-12L,"quark momentum sum rule");
        close(gluon,0,1e-12L,"gluon momentum sum rule");
    }
    for (const auto type:{transition::qq,transition::qg,transition::gq,transition::gg}) {
        const auto k=pdf_formula(type);
        check(!k.kbar.regular.latex().empty() && !k.ktilde.regular.mathematica().empty(),
              "symbolic K kernel");
    }
    const auto virt=massless_vertex(0);
    const auto I=dipoles::integrated({q,qb},{{0,1,1,-cf}},1,1);
    close(I.double_pole+cf*virt.double_pole,0,1e-13L,"double pole");
    close(I.single_pole+cf*virt.single_pole,0,1e-13L,"single pole");
    real max_error=0;
    for (real L:{-1.3L,0.L,.8L}) for (unsigned n=0;n<=4;++n) {
        real qq=I.finite+cf*virt.finite,qg=0;
        const auto weights_at=[&](real h) {
            return pdf_weights({q,qb},2,0,{{0,1,1,-cf*h}},h,std::exp(-L));
        };
        const auto end=weights_at(1);
        for (const auto& [t,w]:nodes) {
            // Resolve both integrable logarithmic endpoints.
            const real den=std::pow(t,4)+std::pow(1-t,4);
            const real z=std::pow(t,4)/den,jac=4*std::pow(t*(1-t),3)/(den*den);
            const real h=std::pow(z,int(n)),r=1-z;
            const auto value=weights_at(h);
            const auto K=[&](transition a){
                return convolution(pdf_kernels(a,z),value,end);
            };
            // Remaining terms are the angular integrals of the two
            // independently tested local R-D remainders above.
            qq+=w*jac*(2*K(transition::qq)-2*cf*r*h);
            qg+=w*jac*(K(transition::gq)+tr*r*(1+3*z)*h/2);
        }
        max_error=std::max({max_error,std::abs(qq-qq_moment(n,L)),std::abs(qg-qg_moment(n,L))});
        close(qq,qq_moment(n,L),1e-9L,"qq Drell-Yan moment");
        close(qg,qg_moment(n,L),1e-9L,"qg Drell-Yan moment");
    }
    std::cout << "PDF sum rules and 30 MSbar Drell-Yan moments passed, max absolute error "
              << max_error << '\n';
}
} // namespace
int main(int argc,char** argv) try {
    check(argc==2,"expected initial-madgraph/real.csv argument");
    drell_yan(argv[1]);
    mixed_soft();
    crossings();
    moments();
    return 0;
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
