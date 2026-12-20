#include "sm_gluon_loop.hpp"
#include "sm_counterterms.hpp"
#include "sm_current.hpp"
#include "model.hpp"
#include "reduce.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>

namespace {
using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
const R pi=std::acos(-1.L);
unsigned checks=0;
R worst=0;
void check(const char* label,C got,C expected,R tol=2.e-12L) {
    const R error=std::abs(got-expected)/std::max(R(1),std::abs(expected));
    if (!(error<tol)) {
        std::cerr<<label<<" got "<<got<<" expected "<<expected<<" error "<<error<<"\n";
        throw std::runtime_error("Gluon cut check failed");
    }
    worst=std::max(worst,error);
    ++checks;
}
template<class F> void rejects(F run) {
    try { run(); }
    catch(const std::invalid_argument&) {++checks;return;}
    throw std::runtime_error("Accepted invalid gluon data");
}

// Independently evaluate each displayed formula, including its logarithm.
using inputs=std::map<std::string,C>;
C eval(const amp_expression& expr,const inputs& values) {
    Algebra a;
    auto value=[&](auto& self,Id i)->C {
        mpq_class q;
        if (a.number(i,q)) return q.get_d();
        const auto& n=a.node(i);
        if (n.head=="Plus" || n.head=="Times") {
            C r=n.head=="Plus"?0:1;
            for (auto j:n.args) r=n.head=="Plus"?r+self(self,j):r*self(self,j);
            return r;
        }
        if (n.head=="Power") return std::pow(self(self,n.args.at(0)),self(self,n.args.at(1)));
        if (n.head=="Log") return std::log(self(self,n.args.at(0)));
        if (n.head=="Pi") return pi;
        if (n.head=="I") return C{0,1};
        if (n.head=="ModelParameter") return values.at(a.node(n.args.at(0)).head);
        return values.at(n.head);
    };
    return value(value,a.parse(expr.str()));
}

void cuts(const model& sm) {
    const auto f=symbolic_gluon_cut(sm);
    if (f.relative_coupling_uv.mathematica(false).find("ModelParameter")==std::string::npos ||
        f.beta0.latex().empty()) throw std::runtime_error("Missing symbolic strong coupling");
    const R alpha=.118L;
    for (unsigned nc:{2,3,5}) for (unsigned nf:{0,3,5,6}) {
        auto m=integrated_gluon_cut(nf,nc);
        inputs params{{"nf",R(nf)},{"TR",.5L},{"CA",R(nc)},{"\"GG\"",std::sqrt(4*pi*alpha)}};
        check("beta",eval(f.beta0,params),(11*R(nc)-2*nf)/3);
        check("moment",eval(f.zeroth,params),m.zeroth);
        check("first",eval(f.first,params),m.first);
        if (nc==3) {
            const auto qcd=qcd_constants::msbar(alpha,nf,{});
            const auto gg=sm_counterterms::closed_fermions(sm,{},alpha,qcd).parameter("GG");
            check("strong variation",eval(f.relative_coupling_uv,params),gg.uv/gg.tree);
            check("beta from cut",-8*pi*qcd.coupling.uv/alpha,m.beta0());
        }
        // Independent quadrature of the helicity sums and the dimensional
        // trace correction. Use symmetry, z=x^4/2, and the endpoint limit.
        const int n=2048;
        R integral=0,first=0;
        for (int i=1;i<=n;++i) {
            const R x=R(i)/n,z=x*x*x*x/2,w=z*(1-z);
            const auto h=transverse_gluon_cut(z,1,nc);
            const R k=h.gg.diagonal/2-nc/w+nf*h.qqbar.diagonal;
            const R measure=4*x*x*x*(i==n?1:i%2?4:2)/(3*n);
            integral+=measure*k;
            first+=measure*(-std::log(w)*k-nf*w);
        }
        check("integrated spin sum",integral,m.zeroth,1.e-10L);
        check("polarization average",first,m.first,1.e-10L);
        for (R z:{.03L,.41L,.5L,.93L}) {
            params["z"]=z;
            params["eps"]=.037L;
            C flip{},qflip{};
            for (int j=0;j<8;++j) {
                const C phase=std::polar(R(1),pi*j/4);
                const auto d=transverse_gluon_cut(z,phase,nc);
                params["rho"]=phase*phase;
                check("gg",d.gg.diagonal,eval(f.gg,params));
                check("qqbar",d.qqbar.diagonal,eval(f.qqbar,params));
                check("gg spin",d.gg.plus_minus,eval(f.gg_flip,params));
                check("qqbar spin",d.qqbar.plus_minus,eval(f.qqbar_flip,params));
                check("subtracted kernel",eval(f.subtracted,params),
                      d.gg.diagonal/2-nc/(z*(1-z))+nf*(.5L-z*(1-z)/.963L));
                flip+=d.gg.plus_minus;
                qflip+=d.qqbar.plus_minus;
            }
            check("gg azimuth",flip,0);
            check("qqbar azimuth",qflip,0);
        }
    }
}

void poles() {
    const auto q=color_leg::fundamental,g=color_leg::adjoint;
    for (R s:{1.L,3.L,82.L}) {
        const R mu2=12,cf=4.L/3;
        const auto p=massless_virtual_poles({q,q},{{0,1,s,-cf}},mu2,5);
        const auto vertex=massless_vertex(std::log(mu2/s));
        check("quark current double pole",2*p.double_pole.real()/cf,vertex.double_pole);
        check("quark current single pole",2*p.single_pole.real()/cf,vertex.single_pole);
        check("timelike phase",p.single_pole.imag(),-pi*cf);
        const auto adj=massless_virtual_poles({g,g},{{1,0,-s,-3}},s,5);
        check("adjoint double",adj.double_pole,-3);
        check("adjoint single",adj.single_pole,-23.L/6);
    }
    const std::vector<color_leg> legs{q,q,g,g};
    const auto formula=symbolic_massless_virtual_poles(legs);
    const C c(.7L,-.1L);
    const std::vector<color_exchange> pairs{
        {1,0,6,-4.L*c/3.L},{0,2,-4,c},{1,2,-2,-c},
        {0,3,-2,-c},{1,3,-4,c},{2,3,6,-3.L*c}};
    auto p=massless_virtual_poles(legs,pairs,17,5);
    inputs params{{"CA",3},{"TR",.5L},{"nf",5},{"mu2",17},{"delta",1.e-18L}};
    for (const auto& pair:pairs) {
        const auto label=std::to_string(std::min(pair.i,pair.j)+1)+"x"+
                         std::to_string(std::max(pair.i,pair.j)+1);
        params["T"+label]=pair.correlated;
        params["s"+label]=pair.invariant;
    }
    check("symbolic double",eval(formula.double_pole,params),p.double_pole);
    check("symbolic single",eval(formula.single_pole,params),p.single_pole);
    check("color conservation",p.double_pole,-13.L*c/3.L);
    check("scale",massless_virtual_poles(legs,pairs,85,5).single_pole-p.single_pole,
                  p.double_pole*std::log(5.L));
    rejects([]{transverse_gluon_cut(0,1);});
    rejects([]{transverse_gluon_cut(.2L,2);});
    rejects([]{integrated_gluon_cut(4,1);});
    rejects([&]{massless_virtual_poles({q,g},{},1,5);});
    rejects([&]{massless_virtual_poles({q,q},{{0,1,0,-1}},1,5);});
    rejects([&]{massless_virtual_poles({q,q,g},{{0,1,2,1},{1,0,2,1},{1,2,1,2}},1,5);});
}
} // namespace

int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Expected models directory");
    cuts(hepcat::model(argv[1],1,"SM",4));
    poles();
    std::cout<<checks<<" gluon cut and virtual pole tests, max scaled error "<<worst<<"\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 1;
}
