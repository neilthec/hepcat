// Signed, renormalized hh -> hh comparison before any SPINAS export.
// The independent MadLoop generation is documented in fermion-madloop/README.md.
#include "sm_higgs_formula.hpp"
#include "sm_scalar_master.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
using namespace hepcat::sm_loop;
using complex=ct_value::number;

void check(complex value, complex expected, const char* label) {
    if (!(std::abs(value-expected)<=1e-10L*(1+std::abs(expected)))) {
        std::cerr<<std::setprecision(16)<<label<<" gave "<<value<<", expected "<<expected<<'\n';
        throw std::runtime_error("Higgs scattering comparison failed");
    }
}
}

int main(int argc, char** argv) try {
    if (argc!=3) throw std::invalid_argument("Usage: sm-higgs-scattering models hhhh.csv");
    const hepcat::model sm(argv[1],1,"SM",4);
    const higgs_formula formula(sm,4);
    ew_inputs in;
    in.mh=95;
    in.mw=80.419L;
    in.scale=in.mz=91.188L;
    in.alpha=1/132.507L;
    in.masses={173}; // Only the top has a nonzero Yukawa coupling.

    std::ifstream reference(argv[2]);
    std::string line;
    if (!std::getline(reference,line) ||
        line!="sqrt_s,cos,born,finite_re,finite_im,pole_re,pole_im,double_pole_re,double_pole_im")
        throw std::runtime_error("Missing MadLoop sample or invalid header");

    long double worst_loop=0, worst_pole=0;
    struct point { long double energy, cosine; };
    const point sample[]={{210,.3L},{250,-.6L},{400,.2L}};
    for (auto [energy,c]:sample) {
        if (!std::getline(reference,line)) throw std::runtime_error("Incomplete MadLoop sample");
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        long double e,cosine,tree,r,i,u1,v1,u2,v2;
        if (!(row>>e>>cosine>>tree>>r>>i>>u1>>v1>>u2>>v2) || !(row>>std::ws).eof())
            throw std::runtime_error("Malformed MadLoop sample");
        check(e,energy,"Center-of-mass energy");
        check(cosine,c,"Scattering angle");

        // The outgoing particles have been crossed in s13 and s14.
        const long double s=energy*energy, twice_p2=(s-4*in.mh*in.mh)/2;
        const long double t=-twice_p2*(1-c), u=-twice_p2*(1+c);
        const auto amp=formula.evaluate(in,{s,t,u},collier_scalar_master).total;
        const auto swap=formula.evaluate(in,{s,u,t},collier_scalar_master).total;
        std::cout<<std::setprecision(12)<<"sqrt(s) = "<<energy<<", cos(theta) = "<<c
                 <<", Born = "<<amp.tree<<", virtual = "<<amp.finite<<'\n';
        check(amp.tree,tree,"MadLoop Born amplitude");
        check(amp.finite,{r,i},"MadLoop complex finite loop");
        check(amp.uv+amp.ir,{u1,v1},"MadLoop single pole");
        check(0,{u2,v2},"MadLoop double pole");
        check(swap.tree,amp.tree,"Born exchange");
        check(swap.finite,amp.finite,"Loop exchange");
        for (const auto& a:{amp,swap}) {
            check(a.uv,0,"UV pole");
            check(a.ir,0,"IR pole");
            worst_pole=std::max({worst_pole,std::abs(a.uv),std::abs(a.ir)});
            worst_loop=std::max(worst_loop,std::abs(a.finite-complex(r,i)));
        }
    }
    if (std::getline(reference,line)) throw std::runtime_error("Unexpected extra MadLoop row");
    std::cout<<"Three signed MadLoop comparisons and final-state exchanges passed. "
             <<"Maximum absolute loop difference = "<<worst_loop
             <<", maximum UV or IR residual = "<<worst_pole<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
