#include "sm_decay_current_spinas.hpp"
#include "sm_linked_spinas.hpp"
#include "model.hpp"
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
constexpr auto header=R"cpp(#pragma once
#include "sm_decay_current.hpp"
#include "sm_gluon_cut.hpp"
#include "model.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace charged_project {
using namespace hepcat::sm_loop;
using complex=ct_value::number;
using real=long double;

// The first daughter defines the new z direction. Use a normalized
// two-component spinor for that direction. In the spin-one case use
// its symmetric square. h and m are twice the spin projections.
class direction {
    complex c,s;
    complex overlap(int h,int m) const {
        if (m>0) return h>0?std::conj(c):std::conj(s);
        return h>0?-s:c;
    }
public:
    direction(real cosine,real phi=0) {
        if (!(cosine>=-1 && cosine<=1) || !std::isfinite(phi))
            throw std::invalid_argument("Invalid daughter direction");
        const real t=std::sqrt((1-cosine)*(1+cosine))/2;
        const real p[]={.5L,t*std::cos(phi),t*std::sin(phi),cosine/2};
        spinas::particle axis(p,0);
        const auto u=axis.rangle();
        c=u.get(0);
        s=u.get(1);
    }
    complex rotate(int spin,int h,int m) const {
        if (spin<0 || spin>2 || h < -spin || h>spin || (spin+h)%2)
            throw std::invalid_argument("Invalid parent spin");
        if (m < -spin || m>spin || (spin+m)%2) return {};
        if (!spin) return 1;
        if (spin==1) return overlap(h,m);
        if (h && m) {const auto u=overlap(h,m); return u*u;}
        if (m) return std::sqrt(2.L)*overlap(1,m)*overlap(-1,m);
        if (h) return std::sqrt(2.L)*overlap(h,1)*overlap(h,-1);
        return std::norm(c)-std::norm(s);
    }
};

// All angles and parent spins use the same loop calculation. Amplitudes
// belonging to different daughter helicities are incoherent. The phase
// of a given daughter pair is common to every initial spin and order.
class decay {
    int spin;
    decay_current_result axis;
    static decay_current_result evaluate(const hepcat::model& sm,const std::string& p,
            const std::string& a,const std::string& b,real scale) {
        const auto f=sew_decay_current(sm,p,a,b);
        auto in=model_ew_inputs(sm);
        if (scale!=0) {
            if (!std::isfinite(scale) || scale<0) throw std::invalid_argument("Invalid scale");
            in.scale=scale;
        }
        return evaluate_decay_current(f,sm,in,f.qcd?model_alpha_s(sm):0);
    }
public:
    decay(const hepcat::model& sm,const std::string& p,const std::string& a,
          const std::string& b,real scale=0):
        spin(sm.particle(p).spin2),axis(evaluate(sm,p,a,b,scale)) {}
    const decay_current_result& reduced() const {return axis;}
    int twice_spin() const {return spin;}
    // Weight includes the parent spin average. For a polarized result
    // multiply weight by (twice_spin()+1).
    decay_current_spin amp(int h,int i,int j,const direction& n) const {
        for (const auto& x:axis.helicities) if (x.first==i && x.second==j) {
            const ct_value u(n.rotate(spin,h,i-j));
            return {i,j,u*x.ew,u*x.qcd,x.weight};
        }
        throw std::invalid_argument("Unknown daughter spin");
    }
};
} // namespace charged_project
)cpp";

constexpr auto driver=R"cpp(#include "charged.hpp"
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    using namespace charged_project;
    if (argc!=2) throw std::invalid_argument("Supply the model directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(10)<<"Model 1, averaged virtual interference in GeV^2, before real radiation\n"
        <<"Parent -> first second     Born       EW pole       EW finite       QCD pole       QCD finite\n";
    for (const auto& [p,a,b]:decay_current_channels(sm)) {
        const decay d(sm,p,a,b);
        const auto& x=d.reduced();
        std::cout<<std::left<<std::setw(16)<<(p+" -> "+a+" "+b)<<std::right;
        for (auto v:{x.born,x.ew_pole,x.ew_finite,x.qcd_pole,x.qcd_finite})
            std::cout<<std::setw(19)<<v;
        std::cout<<'\n';
    }
    const decay z(sm,"Z","b","B");
    const auto x=z.amp(-2,-1,1,direction(.6L));
    std::cout<<"Z to b B, spins -2 -1 1, cos(theta) 0.6\n"
        <<"Born "<<x.ew.tree<<"    finite EW "<<x.ew.finite<<"    finite QCD "<<x.qcd.finite<<'\n';
} catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
)cpp";

std::string spin(int h) {
    return h==0 ? "0" : (h<0?"m":"p")+std::to_string(std::abs(h));
}
std::string field(std::string name) {
    if (!name.empty() && (name.back()=='+' || name.back()=='-')) {
        const auto sign=name.back();
        name.pop_back();
        name+=sign=='+'?"plus":"minus";
    }
    return name;
}
} // namespace

void write_decay_current_spinas(const model& sm,const std::filesystem::path& path) {
    const auto dir=path/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(path/"helicities.tsv");
    index<<"parent\tfirst\tsecond\tspin1\tspin2\tQCD\tstem\n";
    for (const auto& [p,a,b]:decay_current_channels(sm)) {
        const auto f=sew_decay_current(sm,p,a,b);
        for (const auto& h:f.states) {
            const auto x=decay_current_helicity(f,sm,h.first,h.second);
            const auto id=field(p)+"."+field(a)+"."+field(b)+"."+spin(h.first)+"."+spin(h.second);
            index<<p<<'\t'<<a<<'\t'<<b<<'\t'<<h.first<<'\t'<<h.second<<'\t'
                 <<f.qcd.has_value()<<'\t'<<id<<'\n';
            linked::formula(dir,id+".born",x.born);
            linked::formula(dir,id+".ew",x.ew);
            if (f.qcd) linked::formula(dir,id+".qcd",x.qcd);
        }
    }
    linked::project(path,"charged",header,driver);
}
} // namespace hepcat::sm_loop
