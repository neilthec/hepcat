// Build against hepcat_sm_loop. Supply models and open-madloop/gluon.csv.
// No reference values enter the library or the helicity projection.
#include "sm_three_jet.hpp"
#include "sm_open_line.hpp"
#include "sm_dipoles.hpp"
#include "model.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;

namespace {
R check(const char* label,R value,R reference) {
    const R error=std::abs(value-reference);
    if (!(error<=2.e-10L*std::max(1.L,std::abs(reference)))) {
        std::cerr<<std::setprecision(16)<<label<<" calculated "<<value<<" expected "<<reference<<'\n';
        throw std::runtime_error("Three-jet comparison failed");
    }
    return error;
}
// The final-state insertion is spin diagonal after azimuthal integration.
// In the single color tensor all three correlations follow from the Born
// weight. Check the finite sum independently of the general dipole code
// by collecting Casimirs at mu=Q, then evolving the renormalized sum.
struct cancellation_errors {
    R pole{}, finite{}, evolution{};
    void probe(const three_jet_current& j,R a,R b,R c,R mu,R as,const three_jet_value& r,
               R virtual_reference) {
        using p=dipoles::parton;
        const R n=j.nc, cf=(n-1/n)/2, beta=(11*n-2*j.nf)/3, born=r.born;
        const auto i=dipoles::integrated({p::quark,p::antiquark,p::gluon},
            {{0,1,a,(n/2-cf)*born},{0,2,b,-n*born/2},{1,2,c,-n*born/2}},
            born,mu*mu,j.nf,j.nc);
        pole=std::max({pole,check("Double pole cancellation",r.double_pole+i.double_pole/born,0),
                       check("Single pole cancellation",r.single_pole+i.single_pole/born,0)});
        const R q2=a+b+c, pi=std::acos(-1.L);
        const R x=std::log(q2/a), y=std::log(q2/b), z=std::log(q2/c);
        const R constant=2*cf*(5-pi*pi/2)+n*(50.L/9-pi*pi/2)-8*j.nf/9.L;
        const R insertion_q=constant-x*(x+3)/(2*n)
            +n/2*(y*y+z*z+(1.5L+beta/(2*n))*(y+z));
        const R sum=r.finite+i.finite/born;
        // One power of alpha_s in the tree weight fixes the residual log.
        const R log=std::log(mu*mu/q2);
        const R i1=3*cf+beta/2-x/n+n*(y+z);
        const R reference=virtual_reference+insertion_q+log*(i1+log*(cf+n/2));
        finite=std::max(finite,check("Subtracted finite",sum,reference));
        const R evolved=sum-beta/2*log;
        const auto central=three_jet_decay(j,a,b,c,std::sqrt(q2),as);
        evolution=std::max(evolution,check("Finite scale evolution",evolved,central.finite+insertion_q));
    }
};

void test_helicity() {
    using C=std::complex<R>;
    const std::array<box_spinors::spinor,5> frame{{
        {std::sqrt(.5L),0},{-std::sqrt(.3L),std::sqrt(.4L)},
        {std::sqrt(.2L),std::sqrt(.6L)},{1,0},{0,1}}};
    std::array<box_spinors,5> legs{};
    for (int i=0;i<5;++i) for (int j=0;j<2;++j) {
        legs[i].angle[j]=frame[i][j];
        legs[i].square[j]=i<3?frame[i][j]:-frame[i][j];
    }
    const auto p=three_jet_amplitude(legs,1,2,0);
    const auto shifted=three_jet_amplitude(legs,2,2,0);
    const R d=std::log(4.L);
    using leg=color_leg;
    const auto poles=massless_virtual_poles({leg::fundamental,leg::fundamental,leg::adjoint},
        {{0,1,.2L,1.L/6},{0,2,.3L,-1.5L},{1,2,.5L,-1.5L}},1,5);
    // Undo the strong-coupling UV subtraction in the first derivative.
    const C change=d*(2.L*poles.single_pole+integrated_gluon_cut(5).beta0()/2+d*poles.double_pole);
    check("Complex scale evolution",std::abs(shifted.finite_open-p.finite_open-change*p.tree),0);
    check("Axial scale independence",std::abs(shifted.finite_axial-p.finite_axial),0);
    // Cross the series / logarithm boundary and then the heavy-pair cut.
    const auto left=three_jet_amplitude(legs,1,std::sqrt(.5L)+1.e-12L,0);
    const auto right=three_jet_amplitude(legs,1,std::sqrt(.5L)-1.e-12L,0);
    check("Triangle continuity",std::abs(left.finite_axial-right.finite_axial),0);
    const auto above=three_jet_amplitude(legs,1,.4L,0);
    if (!(std::abs(above.finite_axial.imag())>1.e-6L)) throw std::runtime_error("Missing heavy pair cut");
    // The little-group weights are (-1,+1,-2,+1,-1).
    const int weights[5]={-1,1,-2,1,-1};
    for (int i=0;i<5;++i) {
        auto phased=legs;
        const auto phase=std::polar(1.L,.37L);
        for (int j=0;j<2;++j) {
            phased[i].angle[j]*=phase;
            phased[i].square[j]/=phase;
        }
        const auto r=three_jet_amplitude(phased,1,2,0);
        const C w=std::pow(phase,weights[i]);
        for (auto field:{&jet_helicity::tree,&jet_helicity::finite_open,&jet_helicity::finite_axial})
            check("Little-group phase",std::abs(r.*field-w*(p.*field)),0);
    }
}
} // namespace

int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply the models and MadLoop CSV paths");
    test_helicity();
    const auto p=symbolic_three_jet();
    for (const auto* e:{&p.tree,&p.finite_open,&p.finite_axial}) {
        if (e->mathematica().find("SpinorChain")==std::string::npos || e->latex().empty())
            throw std::runtime_error("Missing spinor or LaTeX export");
    }
    if (p.finite_open.latex().find("\\operatorname{Li}_{2}")==std::string::npos ||
        p.finite_axial.latex().find("ttfamily")!=std::string::npos ||
        p.finite_open.mathematica().find("PolyLog")==std::string::npos ||
        p.finite_axial.mathematica().find("LoopAxialF")==std::string::npos)
        throw std::runtime_error("Missing loop functions");
    const model sm(argv[1],1,"SM",4);
    const auto up=sew_open_line(sm,"u","Z",fermion_sector::qcd,true);
    const auto top=sew_open_line(sm,"t","Z",fermion_sector::qcd,true);
    const ew_inputs in;
    const auto g=evaluate_open_line(up,sm,in.mz*in.mz,in);
    const auto t=evaluate_open_line(top,sm,in.mz*in.mz,in);
    const three_jet_current z{g.primary_coupling,g.axial_coupling,{{in.masses[0],0,t.axial_coupling}}};
    std::ifstream csv(argv[2]);
    std::string line;
    if (!std::getline(csv,line) || line.find("s12,s13,s23,mu,alpha_s,born,")!=0)
        throw std::runtime_error("Missing MadLoop table");
    unsigned rows=0;
    cancellation_errors errors;
    // Keep the parent on its mass shell at every scale and color choice.
    const R q2=in.mz*in.mz;
    for (unsigned n:{2u,3u,5u}) for (unsigned nf:{3u,5u,6u}) {
        const three_jet_current j{z.vector,z.axial,{},nf,n};
        const auto at=[&](R mu){return three_jet_decay(j,.37L*q2,.12L*q2,.51L*q2,mu,.118L);};
        for (R ratio:{.13L,.97L,1.7L,5.8L}) {
            const R mu=ratio*in.mz;
            const auto r=at(mu);
            errors.probe(j,.37L*q2,.12L*q2,.51L*q2,mu,.118L,r,r.finite);
        }
    }
    R max_finite=0,max_raw=0;
    while (std::getline(csv,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        R x,y,w,mu,as,born,r2,r1,r0,d,s,f;
        if (!(row>>x>>y>>w>>mu>>as>>born>>r2>>r1>>r0>>d>>s>>f))
            throw std::runtime_error("Invalid MadLoop row");
        const auto r=three_jet_decay(z,x,y,w,mu,as);
        check("Born",r.born,born);
        check("Double pole",r.double_pole,d);
        check("Single pole",r.single_pole,s);
        max_finite=std::max(max_finite,check("Finite",r.finite,f));
        const R k=r.born*as/(2*std::acos(-1.L));
        check("Raw double pole",r.double_pole*k,r2);
        check("Raw single pole",r.single_pole*k,r1);
        max_raw=std::max(max_raw,check("Raw finite",r.finite*k,r0));
        errors.probe(z,x,y,w,mu,as,r,f);
        const auto sw=three_jet_decay(z,x,w,y,mu,as);
        check("Charge conjugation",sw.finite,r.finite);
        const auto degenerate=three_jet_decay({z.vector,z.axial,{{5,5,t.axial_coupling}}},x,y,w,mu,as);
        check("Degenerate doublet",degenerate.axial_interference,0);
        check("Closed current",r.finite-degenerate.finite,r.axial_interference);
        ++rows;
    }
    if (rows!=9) throw std::runtime_error("Incomplete MadLoop grid");
    std::cout<<std::setprecision(8)<<"Three jets passed "<<rows<<" MadLoop points, "
             <<"max absolute finite difference "<<max_finite<<", raw "<<max_raw<<'\n';
    std::cout<<"Virtual plus integrated dipoles, max normalized pole "<<errors.pole
             <<", finite "<<errors.finite<<", scale "<<errors.evolution<<'\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
