#include "sm_loop_clients.hpp"
#include "sm_gluon_lepton.hpp"
#include "sm_linked_spinas.hpp"
#include "model.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto header=R"cpp(#pragma once
#include "sm_gluon_lepton.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace gluon_lepton_project {
using spinas::cvector;
using namespace hepcat::sm_loop;
struct point {
    gluon_lepton_result form;
    // Transverse components in the same basis for both beams, bilinear
    // with no complex conjugation on the incoming polarization.
    cdouble linear(const cvector& p,const cvector& q,int h,int k) const {
        if ((h!=-1 && h!=1) || (k!=-1 && k!=1))
            throw std::invalid_argument("Expected doubled lepton spins");
        if (h!=k) return {};
        return ldouble(h)*form.scalar*(p.get(0)*q.get(0)+p.get(1)*q.get(1))
               +form.axial*(p.get(0)*q.get(1)-p.get(1)*q.get(0));
    }
    cdouble amp(int i,int j,int h,int k,unsigned a,unsigned b) const {
        if ((i!=-2 && i!=2) || (j!=-2 && j!=2) || a>=8 || b>=8)
            throw std::invalid_argument("Expected doubled gluon helicities and colors 0 through 7");
        if (a!=b) return {};
        const auto n=std::sqrt(.5L);
        return linear(cvector(n,cdouble(0,i*n/2)),cvector(n,cdouble(0,-j*n/2)),h,k);
    }
    ldouble amp2() const {return form.averaged();}
    // The crossed spin and color sum is real in the spacelike region.
    static ldouble elastic_squared(const gluon_leptons& channel,ldouble t) {
        return channel.elastic_squared(t);
    }
};
}
)cpp";
constexpr auto driver=R"cpp(#include "gluon_lepton.hpp"
#include "model.hpp"
#include <iostream>
int main(int argc,char** argv) {
    if (argc!=2) return 1;
    const hepcat::model sm(argv[1],1,"SM",4);
    for (auto name:{"e","m","l","ne","nm","nl"}) {
        const hepcat::sm_loop::gluon_leptons process(sm,name);
        const gluon_lepton_project::point x{process.evaluate(500)};
        std::cout<<"gg -> "<<name<<" pair at 500 GeV, averaged |M|^2 = "<<x.amp2()<<'\n';
    }
}
)cpp";
}
void write_gluon_lepton_spinas(const model& sm,const std::filesystem::path& dir) {
    const auto dst=dir/"formulas";
    std::filesystem::create_directories(dst);
    for (std::string name:{"e","m","l","ne","nm","nl"}) {
        const gluon_leptons f(sm,name);
        const bool neutral=sm.particle(name).mass=="0";
        for (int i:{-2,2}) for (int j:{-2,2}) for (int h:{-1,1}) for (int k:{-1,1}) {
            if (neutral && (h!= -1 || k!=1)) continue;
            std::string key=name+".";
            for (int s:{i,j,h,k}) key+=s<0?'m':'p';
            linked::formula(dst,key,f.amplitude({i,j,h,k}));
        }
    }
    clients::gluon_lepton(sm,dir);
}

void clients::gluon_lepton(const model& sm,const std::filesystem::path& dir) {
    const auto dst=dir/"formulas";
    std::filesystem::create_directories(dst);
    for (std::string name:{"e","m","l","ne","nm","nl"})
        linked::formula(dst,name+".elastic_squared",gluon_leptons(sm,name).elastic_squared_formula());
    linked::project(dir,"gluon_lepton",header,driver);
}
} // namespace hepcat::sm_loop
