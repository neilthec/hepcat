// CTest supplies the elementary SM and the independent MadGraph real points.
#include "sm_pair_radiation.hpp"
#include "sm_symbolic_inputs.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>

namespace {
using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using kernel=two_mass_evaluator;

void require(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}
R check(R got,R expected,const std::string& label,R tol=2.e-10L) {
    const R delta=std::abs(got-expected);
    if (!(delta<=tol*std::abs(expected))) {
        std::cerr<<std::setprecision(16)<<label<<", got "<<got<<", expected "<<expected<<"\n";
        throw std::runtime_error("Pair radiation mismatch");
    }
    return expected?delta/std::abs(expected):0;
}

void born_reference(const model& sm,ew_inputs in,const std::string& path) {
    std::ifstream file(path);
    std::string line;
    require(bool(std::getline(file,line)),"Missing massive Born reference");
    R worst=0;
    int rows=0;
    while (std::getline(file,line)) {
        if (line.empty()) continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string id;
        R e,c,ref;
        require(bool(row>>id>>e>>c>>ref) && id=="et","Unrecognized Born row");
        const auto k=make_two_mass_photon(sm,"e","t",e*e,in);
        worst=std::max(worst,check(k.born(c),ref,line,1.e-12L));
        ++rows;
    }
    require(rows==9,"Incomplete massive Born reference");
    std::cout<<rows<<" massive Born squares, maximum relative difference "<<worst<<'\n';
}

void reference(const model& sm,ew_inputs in,const std::string& path) {
    std::ifstream file(path);
    std::string line;
    require(bool(std::getline(file,line)),"Missing MadGraph real photon references");
    if (!line.empty() && line.back()=='\r') line.pop_back();
    require(line=="channel,energy,r,c,z,phi,total,isr,fsr,interference","Unexpected real columns");
    std::map<R,kernel> kernels;
    std::array<R,4> worst{};
    R away=0;
    int points=0;
    while(std::getline(file,line)) {
        if (line.empty()) continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string id;
        R e,r,c,z,phi;
        kernel::terms ref;
        require(bool(row>>id>>e>>r>>c>>z>>phi>>ref.total>>ref.initial>>ref.final>>ref.interference)
                && id=="et","Unrecognized real photon row");
        if (!kernels.count(e)) kernels.emplace(e,make_two_mass_photon(sm,"e","t",e*e,in));
        const auto& k=kernels.at(e);
        const R d=r*(k.s-4*k.m*k.m), beta=std::sqrt(1-4*k.m*k.m/(k.s-d));
        const R x=d*(1-beta*c)/2,y=d*(1+beta*c)/2;
        const auto v=k(x,y,z,phi);
        // A double precision difference of squares of order s can lose
        // accuracy for small beam denominators d*(1-|z|)/2. Track the raw
        // discrepancies and test the exact endpoint limits separately.
        const R den=d*(1-std::sqrt(1-4*k.beam_mass*k.beam_mass/k.s)*std::abs(z))/2;
        const R tol=2.e-10L+std::numeric_limits<double>::epsilon()*k.s/den;
        const R err=check(v.total,ref.total,line,tol);
        worst[0]=std::max(worst[0],err);
        worst[1]=std::max(worst[1],check(v.initial,ref.initial,line,tol));
        worst[2]=std::max(worst[2],check(v.final,ref.final,line));
        worst[3]=std::max(worst[3],check(v.interference,ref.interference,line,tol));
        if (den/k.s>1.e-7L) away=std::max(away,err);
        check(v.initial+v.final+v.interference,v.total,"Coherent sum");
        check(k.scaled(x,y,z,phi).total,v.total*d*d,"Scaled sum");
        ++points;
    }
    require(points==180 && kernels.size()==3,"Incomplete set of MadGraph real points");
    std::cout<<points<<" real photon points. Maximum relative discrepancies"
        <<" total "<<worst[0]<<", initial "<<worst[1]<<", final "<<worst[2]
        <<", interference "<<worst[3]<<", total away from soft collinear corner "<<away<<'\n';
}

// Keep the incident masses in the soft factors, even inside the narrow
// forward peak where the massless approximation misses the angular zero.
void soft(const kernel& k) {
    const R s=k.s,d=s*1.e-12L;
    const R r=4*k.beam_mass*k.beam_mass/s,v=std::sqrt(1-r),b=std::sqrt(1-4*k.m*k.m/s);
    for (R c:{-.55L,.45L}) for (R sign:{-1.L,1.L}) for (R phi:{.69L,2.55L}) {
        const R x=d*(1-b*c)/2,y=d-x,t=std::sqrt(1-c*c);
        const auto straight=k.scaled(x,y,sign,phi);
        require(std::isfinite(straight.total) && straight.total>0,"Massive beam endpoint");
        check(straight.total,k.scaled(x,y,sign,0).total,"Endpoint azimuth",1.e-8L);
        for (R u:{std::sqrt(r),.5L,.82L}) {
            const R z=sign*std::sqrt(1-u*u);
            const R tree=k.born(c*z+t*u*std::cos(phi));
            const R a=4*std::sqrt(s)*v*k.beam_charge*u/(r+v*v*u*u);
            const R f=-4*std::sqrt(s)*b*k.final_charge*t/(1-b*b*c*c);
            const auto real=k.scaled_at_angle(x,y,z,u,phi);
            check(real.initial,a*a*tree,"Massive soft initial");
            check(real.final,f*f*tree,"Massive soft final");
            check(real.interference,2*a*f*tree*std::cos(phi),"Massive soft interference");
        }
    }
}

void symbolic_check(const model& sm,ew_inputs in) {
    const auto output=sew_two_mass_photon(sm,"e","t");
    const auto& q=output.real;
    require(q.total.mathematica().find("LoopX")!=std::string::npos &&
            q.total.latex().find("LoopY")!=std::string::npos,"Missing symbolic output");
    const auto k=make_two_mass_photon(sm,"e","t",250000,in);
    Algebra a;
    validation::parameters par;
    for (const auto& [name,value]:symbolic::bindings(sm,in)) par[name]=value;
    par["LoopS"]=k.s;
    par["Pi"]=std::acos(-1.L);
    auto get=[&](const amp_expression& e){
        return validation::evaluate_scalar(a,validation_detail::import_expression(a,e),par).real();
    };
    for (R z:{-.51L,.14L}) for (R phi:{-.72L,1.32L}) {
        const R x=45000,y=20000;
        par["LoopX"]=x;
        par["LoopY"]=y;
        par["LoopCosTheta"]=z;
        par["LoopPhi"]=phi;
        const auto v=k(x,y,z,phi);
        check(get(output.born),k.born(z),"Symbolic Born");
        check(get(output.soft_pole),pair_soft_pole(k,z).total,"Symbolic soft pole");
        check(get(q.initial),v.initial,"Symbolic initial");
        check(get(q.final),v.final,"Symbolic final");
        check(get(q.interference),v.interference,"Symbolic interference");
        check(get(q.total),v.total,"Symbolic coherent sum");
    }
}
}

int main(int argc,char** argv) try {
    require(argc==3,"Supply the elementary model and massive reference directories");
    model sm(argv[1],1,"SM");
    auto in=model_ew_inputs(sm);
    std::string prefix=std::string(argv[2])+"/physical_";
    born_reference(sm,in,prefix+"born.csv");
    reference(sm,in,prefix+"real.csv");
    soft(make_two_mass_photon(sm,"e","t",250000,in));
    soft(make_two_mass_photon(sm,"m","b",250000,in));
    soft(make_two_mass_photon(sm,"l","m",62500,in));
    symbolic_check(sm,in);
    std::cout<<"Massive soft, endpoint and symbolic checks passed\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
