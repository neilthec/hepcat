// Supply models and tests/checks/massive-ew-madloop/real.csv.
#include "sm_charged_photon.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_real_transition.hpp"
#include "loop_integral.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
const R pi=std::acos(-1.L);
R sq(R x) {return x*x;}
void close(const char* test,R value,R reference,R tol=2.e-11L) {
    const R error=std::abs(value-reference)/std::max(1.L,std::abs(reference));
    if (!(error<=tol)) {
        std::cerr<<std::setprecision(16)<<test<<" found "<<value<<" expected "<<reference<<'\n';
        throw std::runtime_error("Charged photon comparison failed");
    }
}
void madgraph(const model& sm,const std::filesystem::path& path) {
    const auto top=sew_charged_photon(sm,"b","t","W+",true);
    const auto quark=sew_charged_photon(sm,"t","b","W-",false);
    const auto lepton=sew_charged_photon(sm,"nl","l","W-",false);
    unsigned count[3]={};
    R max_diff=0;
    for (const auto& name:{path,path.parent_path()/"Wtau.csv"}) {
        std::ifstream data(name);
        std::string line,channel;
        std::getline(data,line);
        while (std::getline(data,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            ew_inputs in;
            R x,y,ref;
            if (!(row>>channel>>in.mz>>in.mw>>in.mh>>in.masses[0]>>in.masses[1]
                  >>in.masses[8]>>in.scale>>in.alpha>>x>>y>>ref))
                throw std::runtime_error("Malformed MadGraph fixture");
            if (channel!="tbW" && channel!="Wtb" && channel!="Wtau") continue;
            const int index=channel=="tbW"?0:channel=="Wtb"?1:2;
            const auto& current=index==0?top:index==1?quark:lepton;
            const R val=radiative_square(current,sm,in,x,index==0?-x-y:y);
            close("MadGraph",val/ref,1,2.e-8L);
            max_diff=std::max(max_diff,std::abs(val/ref-1));
            ++count[index];
        }
    }
    for (auto n:count) if (n!=12) throw std::runtime_error("Missing MadGraph points");
    std::cout<<"MadGraph real comparisons: "<<count[0]+count[1]+count[2]
             <<", maximum relative difference "<<max_diff<<".\n";
}

void light_limit(const model& sm) {
    const auto light=sew_radiative_current(sm,"t","b","W-");
    const auto massive=sew_charged_photon(sm,"t","b","W-",false);
    ew_inputs in;
    in.masses[0]=in.masses[1]=0;
    close("Massless limit",radiative_square(massive,sm,in,400,510),
          radiative_square(light,sm,in,400,510));
    // The local radiation zero is at 2 y = x for an up-down pair.
    close("Radiation zero",radiative_square(massive,sm,in,940,470),0);
    unsigned rejected=0;
    try {integrate_photon(massive,sm,in);} catch (const std::invalid_argument&) {++rejected;}
    in.masses[0]=30; in.masses[1]=24;
    close("Massive radiation zero",radiative_square(massive,sm,in,940,470),0);
    try {radiative_square(massive,sm,in,1000,-700);} catch (const std::invalid_argument&) {++rejected;}
    try {integrate_photon(massive,sm,in,0);} catch (const std::invalid_argument&) {++rejected;}
    try {integrate_photon(massive,sm,{});} catch (const std::invalid_argument&) {++rejected;}
    if (rejected!=4) throw std::runtime_error("Invalid charge, cutoff or kinematics accepted");
}

void independent(const model& sm,const charged_photon_formula& f,ew_inputs in,R m,R M,R a,R b,int colors) {
    // Direct two-dimensional integration of the exported symbolic
    // square with a local eikonal subtraction at fixed recoil angle.
    const auto result=integrate_photon(f,sm,in);
    const auto cut=integrate_photon(f,sm,in,.03L);
    close("Double pole",result.double_pole,0);
    close("Cutoff",cut.finite,result.finite);
    auto scaled=in;
    scaled.scale*=2;
    close("Scale",integrate_photon(f,sm,scaled).finite-result.finite,
          result.single_pole*std::log(4.L));
    validation::parameters p;
    for (const auto& [name,x]:symbolic::bindings(sm,in)) p[name]=x;
    p["LoopS"]=sq(in.mw);
    Algebra ar;
    p["mu2"]=sq(in.scale);
    auto get=[&](const amp_expression& e){return validation_detail::import_expression(ar,e);};
    auto value=[&](Id id){return validation::evaluate_scalar(ar,id,p).real();};
    const auto k=get(f.square),single=get(f.real.single_density),soft_expr=get(f.real.soft_density);
    const auto remainder=get(f.real.remainder_density);
    const bool incoming=f.incoming_fermion;
    const R P=incoming?M:in.mw,n=incoming?in.mw:M;
    const R limit=1-sq((m+n)/P),v0=std::sqrt(limit*(1-sq((m-n)/P)));
    const auto weights=real_transition_born(sq(in.mw),m,M);
    const R tree=(incoming?-.5L:R(colors)/3)*pi*in.alpha/(2*(1-sq(in.mw/in.mz)))*
                 (weights.vector+weights.axial);
    close("Born",value(get(f.born)),tree);
    R pole=0,finite=0;
    const auto rule=loop_sewing::integral::unit_rule(32);
    for (int sign:{1,-1}) for (auto [u,wu]:rule) {
        const R theta=pi/2*(1-u*u),z=sign*std::sin(theta);
        const R cos=std::cos(theta),dz=wu*pi*u*cos;
        const R A0=(1+(m*m-n*n)/sq(P)-v0*z)/2;
        const R W=sq(v0*cos*(a/A0-b/(1-A0))/2);
        const R soft=tree*in.alpha/(2*pi)*W;
        p["z"]=z;
        if (u>.1L && u<.9L) {
            close("Pole density",value(single),-soft/2);
            close("Soft density",value(soft_expr),soft*std::log(P*limit*cos/(2*in.scale)));
        }
        pole-=dz*soft/2;
        finite+=dz*soft*std::log(P*limit*cos/(2*in.scale));
        for (auto [h,wh]:rule) {
            const R w=limit*(1-h*h),t=sq(P)*(1-w);
            const R v=std::sqrt((1-sq(m+n)/t)*(1-sq(m-n)/t));
            const R A=(1+(m*m-n*n)/t-v*z)/2;
            const R x=sq(P)*w*A,y=sq(P)*w*(incoming?-1:1-A);
            p["s13"]=x; p["s23"]=y;
            const R real=value(k);
            const R density=sq(P)*w*v*real/(32*pi*pi*v0)-soft/w;
            if (h>.2L && h<.8L && u>.2L && u<.8L) {
                p["x"]=w;
                close("Remainder density",value(remainder),density);
            }
            finite+=dz*2*h*limit*wh*density;
        }
    }
    std::cout<<f.field<<","<<f.partner<<"   pole "<<result.single_pole<<" finite "
             <<result.finite<<"   direct quadrature difference "<<std::abs(result.finite-finite)<<"\n";
    close("Pole",pole,result.single_pole);
    close("Finite",finite,result.finite,2.e-9L);
}
}
int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply the model directory and real.csv");
    const model sm(argv[1],1,"SM",4);
    madgraph(sm,argv[2]);
    light_limit(sm);
    ew_inputs in;
    in.masses[0]=30; in.masses[1]=24; in.masses[8]=24;
    independent(sm,sew_charged_photon(sm,"t","b","W-",false),in,30,24,2.L/3,1.L/3,3);
    independent(sm,sew_charged_photon(sm,"nl","l","W-",false),in,0,24,0,1,1);
    in.masses[0]=151;
    independent(sm,sew_charged_photon(sm,"b","t","W+",true),in,24,151,-1.L/3,1,3);
    return 0;
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
