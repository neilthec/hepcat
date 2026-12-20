// CTest supplies the elementary SM and the independent MadGraph real points.
#include "sm_pair_photon.hpp"
#include "sm_pair_spin.hpp"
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
using kernel=pair_photon_evaluator;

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

void reference(const model& sm,const massive_pair_formula& f,ew_inputs in,const char* path) {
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
        if (!kernels.count(e)) kernels.emplace(e,make_pair_photon(f,sm,e*e,in));
        const auto& k=kernels.at(e);
        const R d=r*(k.s-4*k.m*k.m), beta=std::sqrt(1-4*k.m*k.m/(k.s-d));
        const R x=d*(1-beta*c)/2,y=d*(1+beta*c)/2;
        const auto v=k(x,y,z,phi);
        // A double precision difference of squares of order s can lose
        // accuracy for small beam denominators d*(1-|z|)/2. Track the raw
        // discrepancies and test the exact endpoint limits separately.
        const R den=d*(1-std::abs(z))/2;
        const R tol=2.e-10L+std::numeric_limits<double>::epsilon()*k.s/den;
        const R err=check(v.total,ref.total,line,tol);
        worst[0]=std::max(worst[0],err);
        worst[1]=std::max(worst[1],check(v.initial,ref.initial,line,tol));
        worst[2]=std::max(worst[2],check(v.final,ref.final,line));
        worst[3]=std::max(worst[3],check(v.interference,ref.interference,line,tol));
        if (den/k.s>1.e-7L) away=std::max(away,err);
        check(v.initial+v.final+v.interference,v.total,"Coherent sum");
        check(k.scaled(x,y,z,phi).total,v.total*d*d*(1-z*z),"Scaled sum");
        ++points;
    }
    require(points==180 && kernels.size()==3,"Incomplete set of MadGraph real points");
    std::cout<<points<<" real photon points. Maximum relative discrepancies"
        <<" total "<<worst[0]<<", initial "<<worst[1]<<", final "<<worst[2]
        <<", interference "<<worst[3]<<", total away from soft collinear corner "<<away<<'\n';
}

// Separate two-body helicity calculation, including the incident average.
R born(const kernel& k,R s,R z) {
    const R root=std::sqrt(s),p=std::sqrt(s/4-k.m*k.m),big=std::sqrt(root/2+p);
    R sum=0;
    for (int a:{0,1}) for (int h:{-1,1}) for (int j:{-1,1}) {
        pair_detail::spin<R> spin(root,k.m,p,std::sqrt((1+z)/2),std::sqrt((1-z)/2),
                                  big,k.m/big,a,h,j);
        R amplitude=0;
        for (int i:{0,1}) {
            const R zz=(a?k.beam_right:k.beam_left)*(i?k.final_right:k.final_left);
            amplitude+=spin.current(i)*(k.beam_charge*k.final_charge/s+zz/(s-k.mz2));
        }
        sum+=amplitude*amplitude;
    }
    return sum*k.weight;
}

void limits(const kernel& k) {
    const auto s=k.s,m=k.m,ei=k.beam_charge,ef=k.final_charge;
    // Check both eikonal factors and the relative sign for crossing
    // one of the charged pairs. Keep the beam azimuth unintegrated.
    for (R c:{-.61L,.25L}) for (R z:{-.77L,.4L}) for (R phi:{.75L,2.52L}) {
        const R d=s*1.e-12L,beta=std::sqrt(1-4*m*m/s);
        const R a=(1-beta*c)/2,b=1-a,t=std::sqrt(1-z*z),u=std::sqrt(1-c*c);
        const R pt=beta*std::sqrt(s)*u/2,cth=z*c+t*u*std::cos(phi);
        const R tree=born(k,s,cth);
        const auto v=k.scaled(a*d,b*d,z,phi);
        check(v.initial,16*s*ei*ei*tree,"Soft initial");
        check(v.final,4*pt*pt*t*t*ef*ef/(a*a*b*b)*tree,"Soft final");
        check(v.interference,-16*std::sqrt(s)*pt*t*std::cos(phi)*ei*ef/(a*b)*tree,
              "Soft interference");
    }
    // The exact collinear limit contains the reduced-energy Born square
    // and the massless splitting weight 1+(s'/s)^2.
    for (R c:{-.4L,.7L}) for (R z:{-1.L,1.L}) {
        const R d=(s-4*m*m)*.35L,r=s-d,beta=std::sqrt(1-4*m*m/r);
        const auto v=k.scaled(d*(1-beta*c)/2,d*(1+beta*c)/2,z,.91L);
        check(v.initial,8*ei*ei*(s*s+r*r)/r*born(k,r,z*c),"Collinear endpoint");
        check(v.final,0,"Final collinear");
        check(v.interference,0,"Mixed collinear");
    }
}

void symbolic_check(const massive_pair_formula& f,const model& sm,ew_inputs in) {
    const auto q=sew_pair_photon(f,sm);
    require(q.total.mathematica().find("LoopX")!=std::string::npos &&
            q.total.latex().find("LoopY")!=std::string::npos,"Missing symbolic output");
    const auto k=make_pair_photon(f,sm,250000,in);
    Algebra a;
    validation::parameters par;
    for (const auto& [name,value]:symbolic::bindings(sm,in)) par[name]=value;
    par["LoopS"]=k.s;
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
        check(get(q.initial),v.initial,"Symbolic initial");
        check(get(q.final),v.final,"Symbolic final");
        check(get(q.interference),v.interference,"Symbolic interference");
        check(get(q.total),v.total,"Symbolic coherent sum");
        if (!k.beam_charge)
            check(v.total,massive_pair_radiation(f,sm,k.s,in,x,y,z,phi),"Neutral beam");
    }
}
}

int main(int argc,char** argv) try {
    require(argc==3,"Supply the elementary model directory and real photon CSV");
    model sm(argv[1],1,"SM");
    ew_inputs in;
    in.masses.fill(0);
    in.masses[0]=173;
    in.mw=80.419L;
    const auto charged=sew_massive_pair(sm,"e","t");
    reference(sm,charged,in,argv[2]);
    limits(make_pair_photon(charged,sm,250000,in));
    symbolic_check(charged,sm,in);
    symbolic_check(sew_massive_pair(sm,"ne","t"),sm,in);

    in.masses[1]=4.7L;
    const auto bottom=sew_massive_pair(sm,"e","b");
    limits(make_pair_photon(bottom,sm,250000,in));
    std::cout<<"Passed symbolic, neutral, soft and beam-collinear checks\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
