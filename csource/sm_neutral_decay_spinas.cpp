#include "sm_neutral_decay_spinas.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_symbolic_inputs.hpp"
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
bool chiral(const model_particle& f) {
    return f.mass=="0" && f.spin2==1 && f.auxiliary=="L" && f.color==1;
}
}

std::vector<std::string> neutral_daughters(const model& sm) {
    std::vector<std::string> result;
    for (const auto& f:sm.particles()) if (chiral(f)) result.push_back(f.name);
    return result;
}

neutral_decay_formula sew_neutral_decay(const model& sm,const std::string& field) {
    const auto& f=sm.particle(field);
    if (!chiral(f) || field!=f.name)
        throw std::invalid_argument("Expected a massless chiral neutral fermion");
    const auto states=select_decay(sm,"Z",field,f.antiname);
    if (states.zero || states.states.size()!=1 ||
        states.states[0].first!=-1 || states.states[0].second!=1)
        throw std::invalid_argument("Expected one allowed left-handed decay");
    auto current=sew_neutral_current(sm,field);
    auto born=sm.retrieve_amplitude({field,f.antiname,"Z"});
    Algebra a(&sm.algebra());
    const auto take=[&](const amp_expression& e){return validation_detail::import_expression(a,e);};
    const auto B=take(born),g=take(current.left.tree);
    const auto zero=a.integer(0);
    if (g==zero || B==zero || take(current.right.tree)!=zero)
        throw std::invalid_argument("Expected a nonzero purely left neutral coupling");
    // The unique chiral structure is the original model bracket product.
    // Rescale it by each loop coefficient divided by the Born coupling.
    // In particular no extra factor of two enters a signed amplitude.
    const auto x=a.mul({B,a.pow(g,-1)});
    const auto V=take(current.left.vertex),C=take(current.left.counterterm);
    auto product=[&](Id c){
        return amp_expression(a,a.mul({x,c}),{f.mass,f.mass,sm.particle("Z").mass});
    };
    return {std::move(current),std::move(born),product(V),product(C),product(a.add({V,C}))};
}

namespace {
constexpr auto header=R"cpp(#pragma once
#include "model.hpp"
#include "sm_neutral_decay_spinas.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace neutral_project {
using namespace hepcat::sm_loop;
using real=long double;
using complex=ct_value::number;

// Evaluate the scalar moments once per mass and scale, independently
// of the spin axis. All momenta below are physical in the Z rest frame.
class decay {
    real M;
    neutral_result coeff;
    static neutral_result evaluate(const hepcat::model& sm,const std::string& f,real mu) {
        auto in=model_ew_inputs(sm);
        if (mu!=0) {
            if (!std::isfinite(mu) || mu<0) throw std::invalid_argument("Invalid scale");
            in.scale=mu;
        }
        const auto amp=sew_neutral_decay(sm,f);
        auto v=evaluate_neutral_current(amp.current,sm,in);
        if (v.left.photon_double!=complex{} || v.left.photon_single!=complex{} ||
            v.left.photon_finite!=complex{} || v.right.weak.tree!=complex{} ||
            v.right.weak.finite!=complex{})
            throw std::logic_error("Expected a neutral left-handed final state");
        return v;
    }
public:
    decay(const hepcat::model& sm,const std::string& f,real scale=0):
        M(model_ew_inputs(sm).mz),coeff(evaluate(sm,f,scale)) {}
    const neutral_result& reduced() const {return coeff;}

    // Twice-helicities in physical order Z, neutrino, antineutrino.
    // Invalid spin labels are errors. The unused Dirac slots are zero.
    ct_value amp(int h,int i,int j,real cosine,real phi=0) const {
        if ((h!=-2 && h!=0 && h!=2) || (i!=-1 && i!=1) || (j!=-1 && j!=1) ||
            !(cosine>=-1 && cosine<=1) || !std::isfinite(phi))
            throw std::invalid_argument("Invalid decay spin or direction");
        if (i!=-1 || j!=1) return {};
        const auto E=M/2,r=E*std::sqrt((1-cosine)*(1+cosine));
        const real k[]={M,0,0,0}, p[]={E,r*std::cos(phi),r*std::sin(phi),E*cosine};
        const real q[]={E,-p[1],-p[2],-p[3]};
        spinas::particle z(k,M),nu(p,0),anti(q,0);
        // The analytic first leg is the crossed outgoing antineutrino.
        // Its angle spinor changes sign. Symmetrize the massive spin.
        const auto term=[&](int a,int b) {
            return (z.langle(a)*anti.rangle())*(nu.lsquare()*z.rsquare(b));
        };
        const complex X=h==0 ? (term(-1,1)+term(1,-1))/M :
            std::sqrt(2.L)*term(h/2,h/2)/M;
        return ct_value(X)*coeff.left.weak;
    }
};

// Require the exact selection proof before evaluating an excluded decay.
inline ct_value excluded(const hepcat::model& sm,const std::string& parent,
                         const std::string& first,const std::string& second) {
    const auto selection=select_decay(sm,parent,first,second);
    if (!selection.zero || selection.zero->str()!="0")
        throw std::invalid_argument("Allowed decay requires a calculation");
    return {};
}
} // namespace neutral_project
)cpp";

constexpr auto program=R"cpp(#include "neutral.hpp"
#include <iostream>
#include <iomanip>

int main(int argc,char** argv) try {
    using namespace neutral_project;
    if (argc!=2) throw std::invalid_argument("Supply the model directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(14)<<"Z at rest, cos(theta) = 0.6\n";
    for (const auto& f:neutral_daughters(sm)) {
        const decay d(sm,f);
        std::cout<<f<<"    Born and finite amplitude\n";
        for (int h:{-2,0,2}) {
            const auto v=d.amp(h,-1,1,.6L);
            std::cout<<"  "<<h<<"   "<<v.tree<<"   "<<v.finite<<'\n';
        }
        const auto& n=d.reduced();
        std::cout<<"  Width in GeV    "<<n.born_width<<"  ->  "<<n.inclusive_width<<'\n';
        std::cout<<"  h amplitude    "<<excluded(sm,"h",f,sm.antiparticle(f)).finite<<'\n';
    }
    for (const auto v:{"A","G"})
        std::cout<<"Z to "<<v<<v<<"    "<<excluded(sm,"Z",v,v).finite<<'\n';
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_neutral_decay_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    auto emit=[&](const std::string& key,const amp_expression& x) {
        linked::formula(dir,key,x);
    };
    auto excluded=[&](const std::string& p,const std::string& f,const std::string& g) {
        const auto v=select_decay(sm,p,f,g);
        if (!v.zero) throw std::invalid_argument("Decay no longer excluded by spin or exchange");
        emit(p+"."+f+"."+g,*v.zero);
    };
    for (const auto& f:neutral_daughters(sm)) {
        const auto v=sew_neutral_decay(sm,f);
        emit("Z."+f+".born",v.born);
        emit("Z."+f+".vertex",v.vertex);
        emit("Z."+f+".shift",v.shift);
        emit("Z."+f+".loop",v.loop);
        excluded("h",f,sm.antiparticle(f));
    }
    for (auto v:{"A","G"}) excluded("Z",v,v);
    linked::project(output,"neutral",header,program);
}

} // namespace hepcat::sm_loop
