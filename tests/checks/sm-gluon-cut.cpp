// Independent ordinary gluon plus ghost integral, forward spinor
// projection and matched MadLoop insertions in two quark currents.
#include "sm_gluon_cut.hpp"
#include "loop_integral.hpp"
#include "model.hpp"
#ifdef CHECK_SPINAS_TWO
#include "two.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace {
using namespace hepcat::sm_loop;
using hepcat::model;
namespace li=hepcat::loop_sewing::integral;
using R=long double;
using C=std::complex<R>;
const R pi=std::acos(-1.L);
R largest=0;
void require(bool ok,const std::string& reason) {
    if (!ok) throw std::runtime_error(reason);
}
void compare(C a,C b,const std::string& label,R tolerance=2.e-11L) {
    const auto diff=std::abs(a-b);
    if (!(diff<tolerance)) {
        std::cerr<<label<<" "<<a<<" vs "<<b<<" difference "<<diff<<"\n";
        throw std::runtime_error("Gluon projection mismatch");
    }
    largest=std::max(largest,diff);
}
void coefficients(const ct_value& a,const ct_value& b,const std::string& label) {
    compare(a.uv,b.uv,label+" pole");
    compare(a.ir,b.ir,label+" IR");
    compare(a.finite,b.finite,label+" finite");
}

// Test the current projection before any loop integration. A pair of
// null spinors provides a conserved test dyad. Both color orderings
// use the open two-spinor chain y* adj(B) (p-k1) adj(A) x with
// x=(0,1), y=(1,0). This is an algebra test, not a mass replacement
// in the numerical model or either set of scattering comparisons.
void ward() {
    using namespace li;
    const dyad q=momentum(2,0,0,0),p=momentum(1,0,0,1);
    const dyad frame[]={momentum(1,0,0,0),momentum(0,1,0,0),momentum(0,0,1,0),momentum(0,0,0,1)};
    const auto X=[](const dyad& a){return -a[1];};
    const R s=4;
    R xx=0;
    for (const auto& a:frame) xx+=inner(a,a).real()*std::norm(X(a));
    for (const R z:{-.94L,-.5L,0.L,.21L,.89L}) {
        const R t=std::sqrt(1-z*z);
        const auto k1=momentum(1,t,0,z),k2=momentum(1,-t,0,-z),r=momentum(0,2*t,0,2*z);
        const dyad transverse[]={momentum(0,z,0,-t),frame[2]};
        auto end=[&](const dyad& a,const dyad& b,const dyad& k) {
            auto h=p;
            for (unsigned i=0;i<4;++i) h[i]-=k[i];
            return s*(b[3]*(-h[0]*a[1]+h[1]*a[0])-b[1]*(-h[2]*a[1]+h[3]*a[0]))/inner(h,h);
        };
        auto F=[&](const dyad& a,const dyad& b) {
            return X(r)*inner(a,b)+2.L*(inner(q,a)*X(b)-inner(q,b)*X(a));
        };
        auto T=[&](const dyad& a,const dyad& b) {
            return F(a,b)+(end(a,b,k1)-end(b,a,k2))/2.L;
        };
        C ff{},tt{},physical{};
        for (const auto& a:frame) {
            compare(T(k1,a),-X(r)*inner(k2,a),"first Ward contraction");
            compare(T(a,k2),-X(r)*inner(k1,a),"second Ward contraction");
            for (const auto& b:frame) {
                ff+=inner(a,a)*inner(b,b)*std::norm(F(a,b));
                tt+=inner(a,a)*inner(b,b)*std::norm(T(a,b));
            }
        }
        for (const auto& a:transverse) for (const auto& b:transverse)
            physical+=std::norm(T(a,b));
        compare(ff,8*s*xx+4*std::norm(X(r)),"direct two-current term");
        compare(physical,tt-2.L*std::norm(X(r)),"physical polarization sum");
    }
    std::cout<<"Two Ward contractions and physical helicity sums. Maximum difference "
             <<largest<<"\n";
    largest=0;
}

// Feynman gauge, both gluon and ghost, no counterterms. A null probe
// X with X.p=1 selects the momentum product. Terms involving the
// shifted momentum integrate to zero by X.X=0. The four-dimensional
// contraction uses the two ordinary spinor trace pairings. Each extra
// basis direction contributes (1-2x)^2 to the double spin sum.
ct_value conventional(R s,R mu,R alpha) {
    const auto X=li::momentum(1,0,0,1),p=li::momentum(1,0,0,0);
    const li::dyad frame[]={p,li::momentum(0,1,0,0),li::momentum(0,0,1,0),li::momentum(0,0,0,1)};
    const C L(2*std::log(mu)-std::log(std::abs(s)),s>0?pi:0);
    const auto dot=[](const auto& a,const auto& b){return li::inner(a,b);};
    const R unit=3*alpha/(4*pi);
    ct_value total;
    for (auto [t,w]:li::unit_rule(48)) {
        const R t5=t*t*t*t*t,x=t5*t/2,common=1-2*x;
        C pair{};
        for (const auto& A:frame) for (const auto& B:frame) {
            const C v=(1+x)*dot(X,A)*dot(p,B)+common*dot(A,B)*dot(X,p)
                       +(x-2)*dot(B,X)*dot(p,A);
            pair+=dot(A,A)*dot(B,B)*v*v;
        }
        const C density=pair/2.L+x*(1-x); // ghost: -(-x)(1-x)
        const R weight=unit*w*6*t5;
        total.uv+=weight*density;
        total.finite+=weight*(density*(L-std::log(x*(1-x)))-common*common);
    }
    return total;
}

// Current projection minus conventional gluon+ghost. The difference
// is a massless bubble in the same dimensional normalization.
ct_value conversion(R s,R mu,R alpha) {
    const R c=-2*3*alpha/(4*pi);
    return {{},c,{},c*C(2+2*std::log(mu)-std::log(std::abs(s)),s>0?pi:0)};
}

void algebra(const model& sm) {
    const auto f=sew_gluon_two(sm);
    require(f.gauge.str().find("LoopB0")!=std::string::npos &&
            f.total.mathematica().find("LoopB2")!=std::string::npos &&
            f.quarks.latex().find("B_1")!=std::string::npos,"Missing symbolic two-point moments");
    const auto input=model_ew_inputs(sm);
    std::vector<R> grid{-250000,-1,4,625,90000,250000};
    for (unsigned i=0;i<6;++i) grid.push_back(4*input.masses[i]*input.masses[i]);
    const R alpha=.113L;
    for (R s:grid) {
        const R mu=71;
        const auto direct=gluon_two(sm,s,mu,alpha);
        auto replay=[&](const auto& x){return evaluate_gluon_two(x,sm,s,mu,alpha);};
        coefficients(replay(f.gauge),direct.gauge,"gauge");
        coefficients(replay(f.quarks),direct.quarks,"quarks");
        coefficients(replay(f.total),direct.total,"sum");
        compare(direct.total.uv,-7*alpha/(4*pi),"six-flavor running");
        coefficients(direct.gauge,conventional(s,mu,alpha)+conversion(s,mu,alpha),"Feynman projection");
        const auto other=gluon_two(sm,s,2*mu,alpha);
        compare(other.total.finite-direct.total.finite,std::log(4.L)*direct.total.uv,"scale");
        require(direct.total.ir==C{} && direct.total.tree==C{},"Unexpected soft pole or tree");
        if (s<0) compare(direct.total.finite.imag(),0,"spacelike cut");
    }
    for (bool symbolic:{false,true}) {
        bool rejected=false;
        try {if (symbolic) (void)evaluate_gluon_two(f.gauge,sm,0,71,alpha);
             else (void)gluon_two(sm,0,71,alpha);}
        catch (const std::invalid_argument&) {rejected=true;}
        require(rejected,"An on-shell gluon cannot fix the subtracted current coefficient");
    }
    std::cout<<grid.size()<<" symbolic replays and ordinary Feynman integrals. Maximum difference "
             <<largest<<"\n";
}

using event=std::tuple<std::string,R,R>;
struct subtotal {
    std::set<std::string> flavors;
    C pole{},finite{};
    R born{},transfer{},scale{},alpha{};
};
std::map<event,subtotal> matter(const std::filesystem::path& file) {
    std::ifstream in(file);
    std::map<event,subtotal> data;
    std::string line;
    require(bool(std::getline(in,line)),"Missing quark fixture");
    while (std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream r(line);
        std::string channel,slot,flavor;
        R m,E,z,s,mu,alpha,b,d,p,f,i,j;
        require(bool(r>>channel>>slot>>flavor>>m>>E>>z>>s>>mu>>alpha>>b>>d>>p>>f>>i>>j),
                "Invalid quark insertion");
        if (channel=="top") continue; // extra control, not a seventh quark
        auto& x=data[{channel,E,z}];
        require(x.flavors.insert(flavor).second && d==0 && b>0,"Repeated or invalid quark");
        if (x.flavors.size()==1) { x.born=b; x.transfer=s; x.scale=mu; x.alpha=alpha; }
        require(x.born==b && x.transfer==s && x.scale==mu && x.alpha==alpha,"Quark grid mismatch");
        x.pole+=C(p,j)/b;
        x.finite+=C(f,i)/b;
    }
    require(data.size()==16,"Missing quark channels");
    return data;
}

void madloop(const model& sm,const std::filesystem::path& file) {
    auto quarks=matter(file.parent_path().parent_path()/"gluon-quark-vacuum-madloop"/"vacuum.csv");
    std::ifstream in(file);
    std::string line;
    require(bool(std::getline(in,line)),"Missing gluon fixture");
    largest=0;
    unsigned count=0;
    while (std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream r(line);
        std::string channel,extra;
        R E,z,s,mu,alpha,b,op,of,oi,bp,raw,shift,bf,bi;
        require(bool(r>>channel>>E>>z>>s>>mu>>alpha>>b>>op>>of>>oi>>bp>>raw>>shift>>bf>>bi)
                && !(r>>extra) && b>0,"Invalid gluon projection");
        const event k{channel,E,z};
        const auto q=quarks.at(k);
        require(q.flavors==std::set<std::string>{"u","d","c","s","b","t"} &&
                q.transfer==s && q.scale==mu && q.alpha==alpha && q.born==b,"Unmatched gauges or beams");
        quarks.erase(k);
#ifdef CHECK_SPINAS_TWO
        // Two lightlike spinor dyads whose sum or difference carries
        // this exact invariant. No massless approximation to a quark.
        const R w=std::sqrt(std::abs(s))/2;
        const R p[]={w,0,0,w},qv[]={w,0,0,-w};
        two_project::particle a(p,0),zv(qv,0);
        const two_project::transfer t(a,zv,s>0?two_project::crossing::sum:
                                             two_project::crossing::difference);
        const two_project::insertions loop(sm);
        const auto m=loop.gluon(t);
        const C B=std::polar(std::sqrt(b),.37L);
        const auto v=loop.exchange(t,B);
        compare(2.L*std::conj(B)*v.finite/b,q.finite+C(bf,bi)/b,"SPINAS exchange");
#else
        const auto m=gluon_two(sm,s);
#endif
        const auto ordinary=m.gauge-conversion(s,mu,alpha);
        compare(-2.L*ordinary.uv,op/b,"ordinary UV");
        compare(-2.L*ordinary.finite,C(of,oi)/b,"ordinary finite");
        compare(-2.L*m.gauge.uv,bp/b,"background UV");
        compare(-2.L*m.gauge.finite,C(bf,bi)/b,"background finite");
        compare((raw+shift)/b,bf/b,"dimensional trace");
        compare(-2.L*m.total.uv,q.pole+bp/b,"combined UV");
        compare(-2.L*m.total.finite,q.finite+C(bf,bi)/b,"combined finite");
        ++count;
    }
    require(quarks.empty() && count==16,"Incomplete two-current comparison");
    std::cout<<count<<" ordinary, background and six-flavor MadLoop projections. "
             <<"Maximum difference / Born "<<largest<<"\n";
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==2 || argc==3,"Supply models and optionally the MadLoop gauge.csv");
    const model sm(argv[1],1,"SM",4);
    ward();
    algebra(sm);
    if (argc==3) madloop(sm,argv[2]);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 1;
}
