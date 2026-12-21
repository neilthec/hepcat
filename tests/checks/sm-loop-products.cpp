// Compare unreduced two-component products with the lower-rank operators
// and with symbolic scalar reduction. All inputs are below cuts. The separate
// SPINAS example uses physical scattering points and the MadLoop comparison.
#include "sm_higgs_formula.hpp"
#include "higgs_top.hpp"
#include "higgs_vector.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using hepcat::loop_sewing::integral::momentum;
using hepcat::loop_sewing::integral::inner;
using R=long double;
using C=std::complex<R>;

unsigned comparisons=0;
R worst=0;
void require(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}
void compare(C value,C reference,const std::string& name,R tolerance=2e-10L) {
    const R error=std::abs(value-reference)/std::max(1.L,std::abs(reference));
    if (!(error<tolerance)) {
        std::cerr<<name<<" gave "<<value<<", expected "<<reference<<" (scaled error "<<error<<")\n";
        throw std::runtime_error("Inconsistent spin sum or integral");
    }
    ++comparisons;
    worst=std::max(error,worst);
}

// Reject unsupported requests before an empty or vanishing spin product
// could be mistaken for a physical zero.
void input_checks(const hepcat::model& sm,const ew_inputs& in) {
    const boson_loops products(sm,in);
    auto rejects=[](const char* test,auto probe) {
        try { probe(); }
        catch (const std::invalid_argument&) { ++comparisons; return; }
        throw std::runtime_error(std::string("Accepted ")+test);
    };
    const auto nan=std::numeric_limits<R>::quiet_NaN();
    const auto bad=momentum(nan,0,0,0);
    const auto x=momentum(0,1,0,0), p=momentum(0,0,0,40), q=momentum(0,0,0,-40);
    const auto invalid=static_cast<ew_sector>(99);
    rejects("nonfinite momentum",[&]{ products.proper({{"h",bad,{}}}); });
    rejects("nonfinite vector end",[&]{ products.proper({{"Z",p,bad},{"Z",q,x}}); });
    rejects("missing polarization",[&]{ products.proper({{"Z",p,{}},{"Z",q,x}}); });
    rejects("spin two",[&]{ products.proper({{"Gr.+",{},x}}); });
    rejects("internal gluons",[&]{ products.proper({{"G.+",p,x},{"G.-",q,x}}); });
    rejects("unspecified color ordering",[&]{
        products.proper({{"G.+",p,x},{"G.-",q,x},{"G.+",{},x}});
    });
    rejects("off-shell Higgs ends",[&]{ products.higgs({p,q,{}}); });
    product_options opt;
    opt.sector=invalid;
    rejects("invalid sector",[&]{ products.proper({{"h",{},{}}},opt); });
    opt.sector=ew_sector::fermions;
    opt.circulating="T";
    rejects("noncanonical species",[&]{ products.proper({{"h",{},{}}},opt); });
    opt.circulating="W+";
    rejects("wrong sector for species",[&]{ products.proper({{"h",{},{}}},opt); });
    rejects("invalid formula sector",[&]{ higgs_formula(sm,4,invalid); });
    const higgs_formula formula(sm,4);
    rejects("nonfinite invariant",[&]{ formula.evaluate(in,{nan,0,0}); });
    rejects("inconsistent invariants",[&]{ formula.evaluate(in,{1,2,3}); });
}

void two_points(const hepcat::model& sm,const ew_inputs& in,ew_sector sector) {
    const boson_loops products(sm,in);
    const electroweak ew(sm,in);
    product_options opt;
    opt.sector=sector;
    const auto one=products.proper({{"h",{},{}}},opt).loop;
    const auto tadpole=ew.one_point(sector);
    compare(one.uv,tadpole.uv,"Higgs one-point UV");
    compare(one.finite,tadpole.finite,"Higgs one-point finite");

    // The two transverse dyads have product +1. Closing the two open
    // vector ends gives minus the transverse self-energy in this convention.
    const auto x=momentum(0,1,0,0), y=momentum(0,-1,0,0);
    const auto p=momentum(0,0,0,40), q=momentum(0,0,0,-40);
    struct pair { ew_channel channel; std::string a,b; };
    const pair channels[]={{ew_channel::hh,"h","h"}, {ew_channel::aa,"A.+","A.-"},
                           {ew_channel::az,"A.+","Z"}, {ew_channel::zz,"Z","Z"},
                           {ew_channel::ww,"W+","W-"}};
    for (const auto& [ch,a,b]:channels) {
        const auto label=a+b;
        const auto ref=ew.self_energy(ch,-1600,sector).transverse.value;
        const R sign=ch==ew_channel::hh?1:-1;
        const std::vector<boson_end> legs{{a,p,x},{b,q,y}};
        // A massless endpoint produces a logarithm. Use successive Gauss
        // orders and cancel the leading term in (order+1/2)^(-2).
        auto order=[&](unsigned n) {
            opt.order=n;
            const auto value=products.proper(legs,opt).loop;
            compare(value.uv,sign*ref.uv,label+" UV");
            return value.finite;
        };
        auto extrapolate=[](unsigned n,C coarse,C fine) {
            return fine+(fine-coarse)/(std::pow((2*n+.5L)/(n+.5L),2)-1);
        };
        constexpr unsigned n=256;
        const auto coarse=order(n), medium=order(2*n), fine=order(4*n);
        const auto low=extrapolate(n,coarse,medium);
        const auto high=extrapolate(2*n,medium,fine);
        compare(high,low,label+" endpoint refinement");
        compare(high,sign*ref.finite,label+" finite");
    }
}

void photons(const hepcat::model& sm,const ew_inputs& in,ew_sector sector) {
    const boson_loops products(sm,in);
    product_options opt;
    opt.order=18;
    opt.sector=sector;
    const bool top=sector==ew_sector::fermions;
    opt.circulating=top?"t":"W+";
    const R m=in.mh, pi=std::acos(-1.L), cw=in.mw/in.mz;
    const R v=2*in.mw*std::sqrt((1-cw)*(1+cw)/(4*pi*in.alpha));
    const R norm=4*pi*v/(in.alpha*m*m);
    const auto k=momentum(m/2,0,0,m/2), j=momentum(m/2,0,0,-m/2);
    auto check=[&](loop_dyad x,loop_dyad y,C expected,const char* second="A.+") {
        auto z=products.proper({{"h",momentum(-m,0,0,0),{}},{"A.+",k,x},{second,j,y}},opt);
        require(z.products>0,"No photon products");
        compare(z.loop.uv*norm,0,opt.circulating+" hAA UV");
        compare(z.loop.finite*norm,expected,opt.circulating+" hAA finite");
    };
    const auto expected=top?higgs_top(sm,m,in.masses[0]).weighted:higgs_vector(sm,m,in.mw).weighted;
    const R u=1/std::sqrt(2.L);
    const C iu(0,u);
    check(momentum(0,u,iu,0),momentum(0,-u,iu,0),expected);
    check(momentum(0,u,iu,0),momentum(0,-u,-iu,0),0,"A.-");
    // Give both transverse polarizations a gauge shift so the Ward
    // contractions need genuine cancellation between terms.
    const auto x=momentum(1,1,0,1), y=momentum(-2,-1,0,2);
    check(x,y,expected);
    check(momentum(1,0,0,1),y,0);
    check(x,momentum(1,0,0,-1),0);

    if (top) {
        // The coefficient of delta^{ab} keeps the 1/2 from the two
        // generators. The gluons are external, with a closed quark loop.
        const auto gg=products.proper({{"h",momentum(-m,0,0,0),{}},
            {"G.+",k,momentum(0,u,iu,0)},{"G.+",j,momentum(0,-u,iu,0)}},opt);
        const auto gluons=higgs_fermion(sm,"t",m,in.masses[0],48,true);
        const R gnorm=4*pi*v/(model_alpha_s(sm)*m*m);
        compare(gg.loop.uv*gnorm,0,"Top hgg UV");
        compare(gg.loop.finite*gnorm,gluons.weighted,"Top hgg finite");
    }
}

void formats(const higgs_formula& f,unsigned n) {
    const auto bare=f.bare();
    const auto tex=bare.latex(), wl=bare.mathematica(false);
    std::ostringstream code;
    f.write_cpp(code);
    const auto text=code.str();
    require(text.find("higgs_"+std::to_string(n)+"_loop")!=text.npos,
            "Missing C++ loop function");
    for (std::string letter:{"B","C","D"}) {
        const bool present=n==4 || letter!="D";
        const auto head="Loop"+letter+"0";
        require((wl.find(head+"[")!=wl.npos)==present,"Incorrect Mathematica "+head);
        require((tex.find(letter+"_0")!=tex.npos)==present,"Incorrect LaTeX "+head);
        require((text.find("f.master(\""+head+"\"")!=text.npos)==present,"Incorrect C++ "+head);
    }
    require(f.counterterm().mathematica(false).find("DeltaZh")!=wl.npos,
            "Missing external Higgs counterterm");
    require(f.tree().latex().find("Mh")!=tex.npos,"Missing Higgs mass");
}

void higgs(const hepcat::model& sm,const ew_inputs& in,unsigned n,ew_sector sector) {
    const higgs_formula formula(sm,n,sector);
    if (sector==ew_sector::full) formats(formula,n);

    // Equal masses on every external end. Three real Higgs momenta cannot
    // obey these conditions. Use a continuation with real invariants.
    const auto m=in.mh;
    std::vector<loop_dyad> ends;
    higgs_kinematics k{};
    if (n==3) {
        const C r(0,m*std::sqrt(3.L)/2);
        ends={momentum(m,0,0,0),momentum(-m/2,0,0,r),momentum(-m/2,0,0,-r)};
    } else {
        // All three channels differ and none is on an internal Higgs pole.
        const C a(0,m*std::sqrt(.21L)), b(0,m*std::sqrt(.34L)), c(0,m*std::sqrt(.45L));
        ends={momentum(0,a,b,c),momentum(0,a,-b,-c),
              momentum(0,-a,b,-c),momentum(0,-a,-b,c)};
        k={.84L*m*m,1.36L*m*m,1.80L*m*m};
    }
    for (auto p:ends) compare(inner(p,p),m*m,"External shell");
    product_options opt;
    opt.sector=sector;
    opt.order=16;
    const auto direct=boson_loops(sm,in).higgs(ends,opt);
    const auto analytic=formula.evaluate(in,k,{},24);
    const auto name=sector==ew_sector::fermions?"fermions":sector==ew_sector::bosons?"bosons":"full";
    const auto label=std::string(n,'h')+" "+name;
    std::cout<<label<<"   "<<direct.bare.products<<" products"
             <<"   |direct - symbolic| = "<<std::abs(direct.total.finite-analytic.total.finite)
             <<"   |UV residual| = "<<std::abs(direct.total.uv)<<'\n';
    require(direct.bare.products==analytic.bare.products && direct.bare.products>0,
            "Mismatched scalar inventory");
    compare(direct.total.tree,analytic.total.tree,label+" tree");
    compare(direct.counterterm.uv,analytic.counterterm.uv,label+" counterterm UV");
    compare(direct.counterterm.finite,analytic.counterterm.finite,label+" counterterm finite");
    compare(direct.bare.loop.uv,analytic.bare.loop.uv,label+" bare UV");
    compare(direct.bare.loop.finite,analytic.bare.loop.finite,label+" bare finite");
    compare(direct.total.uv,0,label+" direct renormalized UV");
    compare(analytic.total.uv,0,label+" symbolic renormalized UV");
    compare(direct.total.ir,0,label+" direct renormalized IR");
    compare(analytic.total.ir,0,label+" symbolic renormalized IR");
    compare(direct.total.finite,analytic.total.finite,label+" finite");
}
}

int main(int argc,char** argv) try {
    const hepcat::model sm(argc>1?argv[1]:"models",1,"SM",4);
    ew_inputs in;
    in.mh=95;
    // Increase the light fermion masses to keep every direct scalar integral
    // away from internal branch cuts. These are test inputs, in GeV.
    in.masses={173,125,160,133,120,135,155,172,153};
    std::cout<<std::setprecision(12);
    input_checks(sm,in);
    for (const auto sector:{ew_sector::fermions,ew_sector::bosons}) {
        two_points(sm,in,sector);
        photons(sm,in,sector);
    }
    for (const auto sector:{ew_sector::fermions,ew_sector::bosons,ew_sector::full}) {
        higgs(sm,in,3,sector);
        higgs(sm,in,4,sector);
    }
    std::cout<<comparisons<<" checks. Worst scaled difference "<<worst<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
