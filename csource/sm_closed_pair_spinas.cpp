#include "sm_closed_pair_spinas.hpp"
#include "sm_spin_axis_spinas.hpp"
#include "model.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto header=R"cpp(#pragma once
#include "sm_closed_pair.hpp"
#include "sm_gluon_cut.hpp"
#include "spin_axis.hpp"
#include "model.hpp"

namespace closed_project {
using namespace hepcat::sm_loop;
using hepcat_axis::direction;

// Rotate only the spin basis. Neither the imaginary momentum nor a
// continued external spinor belongs in a real SPINAS particle.
class vertex {
    int spin;
    continued_vertex_result axis;
public:
    vertex(const hepcat::model& sm,const std::string& p,const std::string& f,
           long double scale=0):spin(sm.particle(p).spin2) {
        const auto x=sew_closed_pair(sm,p,f);
        auto in=model_ew_inputs(sm);
        if (!(scale>=0 && std::isfinite(scale))) throw std::invalid_argument("Invalid scale");
        if (scale>0) in.scale=scale;
        axis=evaluate_closed_pair(x,sm,in,x.qcd?model_alpha_s(sm):0);
    }
    const continued_vertex_result& reduced() const {return axis;}
    closed_pair_spin amp(int h,int i,int j,const direction& n) const {
        for (const auto& x:axis.helicities) if (x.first==i && x.second==j) {
            const ct_value u(n.rotate(spin,h,i-j));
            return {i,j,u*x.ew,u*x.qcd};
        }
        throw std::invalid_argument("Unknown spin pair");
    }
};
} // namespace closed_project
)cpp";
constexpr auto driver=R"cpp(#include "closed_pair.hpp"
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    using namespace closed_project;
    if (argc!=2) throw std::invalid_argument("Supply the model directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(12)<<"Analytic spin coefficients in GeV, no decay rate\n"
        <<"Parent  Spins  Born  EW pole  EW finite  QCD pole  QCD finite\n";
    for (const std::string p:{"h","Z"}) {
        const vertex v(sm,p,"t");
        for (int i:{-1,1}) for (int j:{-1,1}) {
            const auto x=v.amp(p=="h"?0:i-j,i,j,direction(1));
            std::cout<<p<<" t T   "<<i<<" "<<j<<"    "<<x.ew.tree<<' '<<x.ew.ir<<' '
                <<x.ew.finite<<' '<<x.qcd.ir<<' '<<x.qcd.finite<<'\n';
        }
    }
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_closed_pair_spinas(const model& sm,const std::filesystem::path& path) {
    const auto dir=path/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(path/"helicities.tsv");
    index<<"parent\tfield\tspin1\tspin2\tstem\n";
    for (const std::string p:{"h","Z"}) {
        const auto f=sew_closed_pair(sm,p,"t");
        for (int i:{-1,1}) for (int j:{-1,1}) {
            const auto x=closed_pair_helicity(f,sm,i,j);
            const auto id=p+".t."+(i<0?"m":"p")+(j<0?"m":"p");
            index<<p<<"\tt\t"<<i<<'\t'<<j<<'\t'<<id<<'\n';
            linked::formula(dir,id+".born",x.born);
            linked::formula(dir,id+".ew",x.ew);
            if (f.qcd) linked::formula(dir,id+".qcd",x.qcd);
        }
    }
    linked::spin_axis(path);
    linked::project(path,"closed_pair",header,driver);
}
} // namespace hepcat::sm_loop
