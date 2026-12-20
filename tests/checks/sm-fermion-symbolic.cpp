// Compare the analytic operator built before assigning masses or couplings
// to the fast scalar integration path at two independent parameter points.
#include "model.hpp"
#include "sm_fermion_symbolic.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
unsigned samples=0;
R worst=0;

void require(bool ok,const std::string& reason) {
    if (!ok) throw std::runtime_error(reason);
}

void compare(ew_term x,ew_term y,const std::string& label) {
    auto check=[&](std::complex<R> a,std::complex<R> b) {
        const auto delta=std::abs(a-b)/std::max({1.L,std::abs(a),std::abs(b)});
        if (!(delta<2.e-11L)) {
            std::cerr<<label<<" analytic "<<a<<" direct "<<b<<'\n';
            throw std::runtime_error("Symbolic fermion product mismatch");
        }
        worst=std::max(worst,delta);
        ++samples;
    };
    check(x.uv,y.uv);
    check(x.ir,y.ir);
    check(x.finite,y.finite);
}

void exercise(const hepcat::model& sm,const std::string& name,fermion_sector kind) {
    // No numbers have been assigned at this point.
    const auto expr=sew_fermion(sm,name,kind);
    const auto text=expr.left.str();
    require(text.find("LoopS")!=text.npos && text.find("LoopB1")!=text.npos &&
            text.find("ModelParameter")!=text.npos,"Expected symbolic external invariant and mass");
    require(expr.left_ct.str().find("LoopS")==text.npos &&
            expr.mass_ct.str().find("LoopS")==text.npos,"On-shell point was not substituted");
    if (sm.particle(name).mass=="0") {
        require(expr.right.str()=="0" && expr.scalar.str()=="0" && expr.mass_ct.str()=="0",
                "Unexpected neutrino mass or right end");
    } else {
        require(expr.left_ct.str().find("Prime")!=text.npos,"Missing differentiated loop");
        require(expr.left_ct.latex().find("\\prime")!=text.npos,"Missing slope notation");
    }
    ew_inputs alternate;
    alternate.masses={159,0,0,0,0,0,0,0,0};
    alternate.mh=119;
    alternate.mw=78.5L;
    alternate.mz=92.5L;
    alternate.scale=150;
    alternate.alpha=1/128.L;
    for (const auto& p:{ew_inputs{},alternate}) {
        const R strong=p.mh==119?.114L:.118L;
        const fermion_loop fast(sm,p,strong);
        const auto ct=fast.on_shell(name,kind);
        auto eval=[&](const auto& x,R s=0) { return evaluate_fermion(x,sm,s,p,strong); };
        compare(eval(expr.mass_ct),ct.mass,name+" additive mass");
        compare(eval(expr.left_ct),ct.left,name+" left field");
        compare(eval(expr.right_ct),ct.right,name+" right field");
        for (R s:{-15340.L,0.L,151000.L}) {
            const auto f=fast.self_energy(name,s,kind);
            compare(eval(expr.left,s),f.left.value,name+" left");
            compare(eval(expr.right,s),f.right.value,name+" right");
            compare(eval(expr.scalar,s),f.scalar.value,name+" scalar");
        }
    }
}
} // namespace

int main(int argc,char** argv) try {
    using namespace hepcat::sm_loop;
    require(argc==2,"Expected models directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(12);
    for (const auto* name:{"t","b","c","s","u","d","e","m","l","ne","nm","nl"})
        exercise(sm,name,fermion_sector::full);
    for (auto part:{fermion_sector::qed,fermion_sector::weak,fermion_sector::qcd,fermion_sector::electroweak})
        exercise(sm,"t",part);
    const auto qed=sew_fermion(sm,"e",fermion_sector::qed);
    require(qed.left.str()==qed.right.str(),"Vector spin sums must agree");
    require(qed.left.latex().find("B_1")!=std::string::npos,"Missing moment type");
    const hepcat::amp_expression other("Plus[LoopC0[a,b,c,d,e,f],LoopD0[a,b,c,d,e,f,g,h,i,j]]",{"0","0"});
    const auto tex=other.latex();
    require(tex.find("C_0")!=tex.npos && tex.find("D_0")!=tex.npos,"Triangle or box formatting");
    std::cout<<"Symbolic QED momentum coefficient\n"<<qed.left.latex()<<'\n';
    std::cout<<"Two-point and on-shell coefficients, "<<samples
             <<" real pole and complex finite comparisons, max scaled difference "<<worst<<'\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
