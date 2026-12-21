#include "sm_radiative_higgs.hpp"
#include "sm_linked_spinas.hpp"
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
constexpr auto header=R"cpp(#pragma once
#include "sm_radiative_higgs.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace radiative_project {
using namespace hepcat::sm_loop;
using real=long double;
using complex=std::complex<real>;

class decay {
    higgs_inputs p;
    bool za,gg;
    decay_result result;
    real m,k;
    complex form;
public:
    decay(const hepcat::model& sm,const std::string& channel,unsigned order=96)
        :p(model_higgs_inputs(sm)),za(channel=="za"),gg(channel=="gg"),
         result(radiative_higgs(sm,channel).evaluate(order)),m(za?p.mz:0),
         k((p.mh-m)*(p.mh+m)/(2*p.mh)),
         form(result.form_factor*((gg?p.alpha_s:p.alpha)/(4*std::acos(-1.L)*p.vev))) {}
    const decay_result& reduced() const {return result;}

    // Outgoing helicities in the parent rest frame. For two gluons this
    // gives the coefficient of delta^{ab}. Use the spinor phase of SPINAS.
    complex amp(int i,int j,real cosine,real phi=0) const {
        if ((i!=-2 && i!=2 && !(za && !i)) || (j!=-2 && j!=2) ||
            !(cosine>=-1 && cosine<=1) || !std::isfinite(phi))
            throw std::invalid_argument("Invalid direction or daughter helicity");
        if (i!=j) return {};
        const real t=k*std::sqrt((1-cosine)*(1+cosine));
        const real q[]={p.mh-k,t*std::cos(phi),t*std::sin(phi),k*cosine};
        const real r[]={k,-q[1],-q[2],-q[3]};
        spinas::particle a(q,m),b(r,0);
        const auto z=i>0 ? (za?a.langle(-1):a.langle())*b.rangle()
                         : (za?a.lsquare(1):a.lsquare())*b.rsquare();
        return form*z*z;
    }
    real squared(int i,int j,real cosine,real phi=0) const {
        return (gg?8:1)*std::norm(amp(i,j,cosine,phi));
    }
};
} // namespace radiative_project
)cpp";
constexpr auto driver=R"cpp(#include "radiative.hpp"
#include <iostream>
#include <iomanip>
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply the HEPCAT model directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<"Ordered daughters    M(++) [GeV]    spin and color sum [GeV^2]    width [GeV]\n";
    for (const auto* key:{"aa","za","gg"}) {
        const radiative_project::decay x(sm,key);
        std::cout<<key<<"  "<<std::setprecision(15)<<x.amp(2,2,.6L)<<"    "
                 <<x.reduced().squared<<"    "<<x.reduced().width<<'\n';
    }
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
)cpp";
}

void write_radiative_higgs_spinas(const model& sm,const std::filesystem::path& output) {
    const auto folder=output/"formulas";
    std::filesystem::create_directories(folder);
    for (const std::string key:{"aa","za","gg"}) {
        const radiative_higgs x(sm,key);
        linked::formula(folder,key+".coefficient",x.coefficient());
        for (int i:{-2,0,2}) if (i || key=="za") for (int j:{-2,2})
            linked::formula(folder,key+"."+(i==0?"0":i>0?"p":"m")+(j>0?"p":"m"),x.amplitude(i,j));
    }
    linked::project(output,"radiative",header,driver);
}
} // namespace hepcat::sm_loop
