// Link to hepcat_sm_loop. Supply the directory with the elementary model.
#include "model.hpp"
#include "sm_pair_vertex.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
const R pi=std::acos(-1.L);

R worst=0;
void check(C x,C y,const char* label,R tol=3.e-11L) {
    const R delta=std::abs(x-y)/std::max(1.L,std::abs(y));
    if (!(delta<tol)) {
        std::cerr<<std::setprecision(16)<<label<<" calculated "<<x<<", expected "<<y<<"\n";
        throw std::runtime_error("Pair vertex mismatch");
    }
    worst=std::max(worst,delta);
}

// An independent timelike integral. Here z=exp(-2 rapidity) is always
// less than .34 for the test energies, including for a physical top.
R dilog(R z) {
    R sum=0,x=z;
    for (int n=1;n<100;++n) {
        sum+=x/(n*n);
        x*=z;
        if (x<1.e-24L) return sum;
    }
    throw std::runtime_error("Slow dilogarithm series");
}

void timelike(R m,R s,R mu,const pair_vertex& v) {
    const R m2=m*m,b=std::sqrt(1-4*m2/s),y=2*std::acosh(std::sqrt(s)/(2*m));
    const C w{y,-pi},j=-2.L*w/(s*b);
    // Integrate log(cosh(t*w/2)) by splitting off the large rapidity.
    const C jlog=j*(C(std::log(mu*mu/(s-4*m2)),pi)+w/2.L+
                   2.L*(dilog(std::exp(-y))+pi*pi/12)/w);
    const R lm=2*std::log(mu/m);
    const C soft=(2*m2-s)*jlog;
    const C pole=(2*m2-s)*j-2.L;
    for (auto* x:{&v.vector,&v.axial,&v.scalar,&v.pseudoscalar}) {
        check(x->single_pole,pole,"Soft coefficient");
        check(x->double_pole,0,"Massive double pole");
        check(x->uv,0,"On-shell counterterms");
    }
    // Separate longitudinal projection of the axial insertion. With
    // X=q-p the linear moment gives (s-4m²) J and the double insertion
    // gives 1+(s-4m²) J/2 after taking its angular trace.
    const C log=lm+2+(s-4*m2)*j/2.L;
    const C longitudinal=soft-(s-4*m2)*j+1.L+(s-4*m2)*j/2.L+log-1.L-(4+3*lm);
    check(v.pseudoscalar.finite,longitudinal,"Axial Ward identity");
    check(v.scalar.finite,soft-2.L-2*lm-4*m2*j,"Scalar");
    check(v.vector.finite,soft-4.L-2*lm+1.5L*(4*m2-s)*j,"Vector");
    check(v.axial.finite,soft-4.L-2*lm+(2*m2-1.5L*s)*j,"Axial");
    check(v.momentum.finite,-2*m*j,"Momentum");
    check(v.momentum.single_pole,0,"Momentum IR pole");
    check(v.momentum.double_pole,0,"Momentum double pole");
    check(v.momentum.uv,0,"Momentum UV pole");
}

// Independent diagram result for the on-shell vector vertex, used here
// only for validation. W. Bernreuther et al., Nucl. Phys. B 706 (2005)
// 245-324, https://arxiv.org/pdf/hep-ph/0406046v2#page=27, Eqs. (50)-(52)
// and (68)-(69). At one loop the exchanged massless vector has only
// the overall color factor. Set C_F=1 for QED and multiply by two
// to convert alpha/(2 pi) to alpha/(4 pi). Use D=4-2 epsilon, mu=m,
// on-shell external fields and remove their common C(epsilon).
R reference_error=0;
void published(R m,R s) {
    // Rationalize x so light masses survive the timelike continuation.
    const R sum=std::sqrt(std::abs(s-4*m*m))+std::sqrt(std::abs(s));
    const R x=(s<0?1:-1)*4*m*m/(sum*sum);
    const C l{std::log(std::abs(x)),s<0?0:pi};
    // H(-1,0;x) = integral_0^x log(t)/(1+t) dt along the upper edge.
    // Evaluate directly by its convergent series on this grid.
    if (std::abs(x)>.35L) throw std::runtime_error("Outside HPL test grid");
    C h{};
    R power=x;
    for (int n=1;n<=72;++n,power*=-x) h+=power*(l-1.L/n)/R(n);
    const R a=(1+x*x)/(1-x*x),b=(x-1)/(2*(1+x));
    const C pole=-2.L*(1.L+a*l);
    const C f1=-2.L*(2.L+b*l-a*(pi*pi/6-2.L*l-l*l/2.L+2.L*h));
    const C f2=(-4*x/(1-x*x))*l;
    const auto v=evaluate_pair_vertex(m,s,m);
    // The two-component external mass relations give F1=V+m T,
    // F2=-m T. Compare complex coefficients before any spin sum.
    auto compare=[](C got,C expected,const char* label) {
        check(got/expected,1,label);
        reference_error=std::max(reference_error,std::abs(got-expected)/std::abs(expected));
    };
    compare(v.vector.single_pole+m*v.momentum.single_pole,pole,"Published F1 pole");
    compare(v.vector.finite+m*v.momentum.finite,f1,"Published F1");
    compare(-m*v.momentum.finite,f2,"Published F2");
    check(v.momentum.single_pole,0,"Published F2 pole");
}

void threshold() {
    // Independent 50-decimal quadrature of log(cosh(t w/2)), before
    // extracting the endpoint log. The binary offsets are exact even
    // where long double has the same precision as double.
    const auto upper=evaluate_pair_vertex(1,4+0x1p-38L,1);
    const auto lower=evaluate_pair_vertex(1,4-0x1p-38L,1);
    check(upper.vector.finite,C(10349022.304490793886L,-86767851.464722577009L),
          "Vertex just above threshold");
    check(lower.vector.finite,C(-86767859.464467855968L,0),"Vertex just below threshold");
    try {evaluate_pair_vertex(1,4,1);}
    catch (const std::invalid_argument&) {return;}
    throw std::runtime_error("Accepted the singular pair threshold");
}

void test(const model& sm,const std::string& name,R m,ew_inputs in) {
    const auto z=sew_open_line(sm,name,"Z",fermion_sector::qed);
    const auto h=sew_open_line(sm,name,"h",fermion_sector::qed);
    const auto zero=evaluate_pair_vertex(m,0,in.scale);
    check(zero.vector.finite+m*zero.momentum.finite,0,"Charge");
    check(-m*zero.momentum.finite,2,"Magnetic moment");
    check(zero.axial.finite,zero.pseudoscalar.finite,"Zero transfer axial divergence");
    check(m*m*pair_detail::vertex_moments(m,0,in.scale)[4].finite,7.L/6,
          "Unprojected axial moment at zero transfer");
    for (R s:{-250000.L,2*m*m,160000.L,250000.L,562500.L}) {
        const auto v=evaluate_pair_vertex(m,s,in.scale);
        const auto angular=pair_detail::vertex_moments(m,s,in.scale)[4];
        check(s*angular.finite,v.pseudoscalar.finite-v.axial.finite,"Axial angular moment");
        if (s>4*m*m) timelike(m,s,in.scale,v);
        if (s<0 || s>4*m*m) published(m,s);
        const auto g=evaluate_open_line(z,sm,s,in);
        const auto b=evaluate_open_line(h,sm,s,in);
        check(v.vector.finite,g.primary.finite,"Model vector");
        check(v.momentum.finite,g.momentum.finite,"Model momentum");
        check(v.axial.finite,g.axial.finite,"Model axial");
        check(v.scalar.finite,b.primary.finite,"Model scalar");
        const auto u=evaluate_pair_vertex(m,s,2*in.scale);
        for (auto member:{&pair_vertex::vector,&pair_vertex::momentum,&pair_vertex::axial,
                          &pair_vertex::scalar,&pair_vertex::pseudoscalar}) {
            check((u.*member).finite-(v.*member).finite,std::log(4.L)*(v.*member).single_pole,
                  "Scale variation");
        }
    }
}
}

int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply the model directory");
    model sm(argv[1],1,"SM");
    const auto in=model_ew_inputs(sm);
    const auto f=sew_pair_vertex();
    if (f.pseudoscalar.finite.mathematica().find("LoopJLog")==std::string::npos ||
        f.axial.finite.latex().find("LoopM")==std::string::npos)
        throw std::runtime_error("Missing symbolic vertex");
    threshold();
    test(sm,"e",in.masses[6],in);
    test(sm,"l",in.masses[8],in);
    test(sm,"b",in.masses[1],in);
    test(sm,"t",in.masses[0],in);
    std::cout<<"Published F1 and F2 at four spacelike and twelve timelike points. "
             <<"Maximum relative error "<<reference_error<<'\n';
    std::cout<<"Electron, tau, bottom and top vertex checks. Maximum normalized error "<<worst<<'\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
