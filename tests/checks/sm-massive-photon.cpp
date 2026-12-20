// Supply models and tests/checks/massive-ew-madloop/real.csv. Build test_sm_massive_photon against hepcat_sm_loop.
#include "sm_massive_photon.hpp"
#include "sm_symbolic_inputs.hpp"
#include "loop_integral.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <iostream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
const R pi=std::acos(-1.L);
R max_pole=0,max_error=0;
void close(const char* test,R value,R reference,R tol=2.e-11L) {
    const R error=std::abs(value-reference)/std::max(1.L,std::abs(reference));
    if (!(error<=tol)) {
        std::cerr<<std::setprecision(16)<<test<<" found "<<value<<" expected "<<reference<<'\n';
        throw std::runtime_error("Massive photon comparison failed");
    }
}

void madgraph(const model& sm,const char* path) {
    const auto Z=sew_massive_photon(sm,"b","Z");
    const auto h=sew_massive_photon(sm,"b","h");
    std::ifstream data(path);
    std::string line,channel;
    std::getline(data,line);
    unsigned count[2]={};
    R max_diff=0;
    while (std::getline(data,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        ew_inputs in;
        R x,y,ref;
        if (!(row>>channel>>in.mz>>in.mw>>in.mh>>in.masses[0]>>in.masses[1]
              >>in.masses[8]>>in.scale>>in.alpha>>x>>y>>ref))
            throw std::runtime_error("Malformed MadGraph fixture");
        if (channel!="Zb" && channel!="hb") continue;
        const bool second=channel=="hb";
        const R val=radiative_square(second?h:Z,sm,in,x,y);
        close("MadGraph",val/ref,1,2.e-8L);
        max_diff=std::max(max_diff,std::abs(val/ref-1));
        ++count[second];
    }
    if (count[0]!=12 || count[1]!=12) throw std::runtime_error("Missing MadGraph points");
    std::cout<<"MadGraph real comparisons: "<<count[0]+count[1]
             <<", maximum relative difference "<<max_diff<<".\n";
}

void independent(const model& sm,const massive_photon_formula& f,ew_inputs in) {
    // Directly integrate the exported x,z expressions. The library
    // integrates one angle analytically, then uses the pair rapidity.
    const auto v=evaluate_massive_photon(f,sm,in);
    const auto& g=v.vertex;
    const R s=g.s,m=g.mass,b2=1-4*m*m/s;
    validation::parameters p;
    for (const auto& [name,x]:symbolic::bindings(sm,in)) p[name]=x;
    p["LoopS"]=s; p["mu2"]=in.scale*in.scale;
    Algebra a;
    auto get=[&](const amp_expression& e){return validation_detail::import_expression(a,e);};
    auto eval=[&](Id k){return validation::evaluate_scalar(a,k,p).real();};
    const auto single=get(f.real.single_density),soft=get(f.real.soft_density);
    const auto hard=get(f.real.remainder_density),real=get(f.square);
    close("Born",eval(get(f.born)),v.born);
    const auto rule=loop_sewing::integral::unit_rule(32);
    R pole=0,finite=0;
    for (const auto& [u,w]:rule) {
        // z=sin(theta), theta in [0,pi/2], smooth the integrable
        // logarithm at z=1. Reflect the symmetric angle.
        const R t=1-u,angle=pi/2*(1-t*t);
        const R z=std::sin(angle),weight=w*2*pi*t*std::cos(angle);
        p["z"]=z;
        pole+=weight*eval(single);
        finite+=weight*eval(soft);
        for (const auto& [h,wh]:rule) {
            const R x=b2*(1-h*h);
            p["x"]=x;
            finite+=weight*2*b2*h*wh*eval(hard);
        }
    }
    close("Integrated real pole",pole,v.real.single_pole);
    close("Integrated real finite",finite,v.real.finite,5.e-9L);
    max_error=std::max(max_error,std::abs(finite-v.real.finite));
    for (R x:{.02L,.11L,.28L}) {
        const R s13=s*x,s23=s*.13L;
        p["s13"]=s13; p["s23"]=s23;
        close("Local real square",eval(real),radiative_square(f,sm,in,s13,s23));
    }
    if (f.finite.mathematica().find("LoopJLog")==std::string::npos ||
        f.square.latex().empty() || f.real.soft_density.plain_text().empty())
        throw std::runtime_error("Incomplete formula export");
}

void compare(const model& sm,const std::string& field,const std::string& parent,R charge) {
    const auto photon=sew_massive_photon(sm,field,parent);
    ew_inputs in;
    const auto x=evaluate_massive_photon(photon,sm,in);
    const auto y=evaluate_massive_photon(photon,sm,in,.006L);
    const auto s=x.vertex.s,m=x.vertex.mass,beta=std::sqrt(1-4*m*m/s);
    close("Normalization",x.vertex.loop_factor,charge*charge*in.alpha/(4*pi));
    close("UV",std::abs(decay_projection(x.vertex).ratio.uv),0);
    close("Double pole",x.double_pole,0);
    close("Single pole",x.real.single_pole+x.single_pole,0);
    max_pole=std::max(max_pole,std::abs(x.real.single_pole+x.single_pole));
    close("Cutoff",y.real.finite,x.real.finite);
    close("Phase space",x.born*beta/(16*pi*std::sqrt(s)),x.born_width);
    close("Inclusive",(x.born+x.finite+x.real.finite)*beta/(16*pi*std::sqrt(s)),x.inclusive_width);
    in.scale*=2;
    auto z=evaluate_massive_photon(photon,sm,in);
    close("Scale",z.inclusive_width,x.inclusive_width);
    close("Virtual scale law",z.finite-x.finite,std::log(4.L)*x.single_pole);
    if (field=="e" && parent=="Z")
        close("Light limit",x.inclusive_width/x.born_width,1+.75L*in.alpha/pi,1.e-9L);
    if (field=="b") {
        // Bare color stripped exchange is the same open product for QCD
        // and photons. Test the normalization including all Born colors.
        const auto qcd=sew_open_line(sm,field,parent);
        const R as=.118L;
        auto v=decay_projection(evaluate_open_line(qcd,sm,s,in,as));
        close("QCD normalization",z.finite,v.born*in.alpha*charge*charge*v.ratio.finite.real()/(2*pi));
        in.masses[1]=24;
        independent(sm,photon,in);
    }
}
}
int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply the model directory and real.csv");
    const model sm(argv[1],1,"SM",4);
    madgraph(sm,argv[2]);
    for (const auto parent:{"h","Z"}) {
        compare(sm,"b",parent,-1.L/3);
        compare(sm,"c",parent,2.L/3);
        compare(sm,"l",parent,-1);
        compare(sm,"e",parent,-1);
    }
    auto z=sew_massive_photon(sm,"b","Z");
    ew_inputs in;
    unsigned rejected=0;
    for (R m:{0.L,50.L}) {
        in.masses[1]=m;
        try {evaluate_massive_photon(z,sm,in);} catch (const std::invalid_argument&) {++rejected;}
    }
    try {sew_massive_photon(sm,"ne","Z");} catch (const std::invalid_argument&) {++rejected;}
    if (rejected!=3) throw std::runtime_error("Invalid photon input accepted");
    std::cout<<"Eight massive charged-pair decays, maximum IR residual "<<max_pole
             <<" GeV^2. Integrated real formula difference "<<max_error<<" GeV^2.\n";
    return 0;
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
