// Pass the path to the elementary models. CTest runs from the build directory.
#include "model.hpp"
#include "sm_neutral_exchange.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
const R pi=std::acos(-1.L);
R largest=0;

void close(C a,C b,const std::string& label,R tolerance=2.e-12L) {
    const auto difference=std::abs(a-b);
    if (!(difference<tolerance)) {
        std::cerr<<label<<" got "<<a<<" expected "<<b<<'\n';
        throw std::runtime_error("Neutral or charged exchange mismatch");
    }
    largest=std::max(largest,difference);
}

void require(bool ok,const std::string& label) {
    if (!ok) throw std::runtime_error(label);
}

// Rescaling each Laurent series before coupling the two ends retains
// both weak UV poles and IR poles, including those on the vector leg.
void scale(const ct_value& a,C dbl,const ct_value& b) {
    const R delta=std::log(4.L);
    close(a.tree,b.tree,"Tree independent of scale");
    close(a.uv,b.uv,"Ultraviolet residue");
    close(a.ir+delta*dbl,b.ir,"Infrared residue");
    close(a.finite+delta*(a.uv+a.ir+delta*dbl/2.L),b.finite,"Finite scale law");
}

void neutral(const model& sm,ew_inputs in) {
    auto twice=in;
    twice.scale*=2;
    auto neutrino=sew_neutral_exchange(sm,"ne","A.+");
    require(neutrino.fermion_insertions==1 && neutrino.vector_insertions==1,
            "Both charged insertions required for a neutrino");
    require(neutrino.left.counterterm.mathematica().find("DeltaZA")!=std::string::npos,
            "Missing photon mixing");
    auto z=sew_neutral_exchange(sm,"b","Z");
    require(z.left.vertex.mathematica().find("LoopS")!=std::string::npos &&
            z.left.vertex.mathematica().find("Mt")!=std::string::npos &&
            z.left.counterterm.mathematica().find("DeltaAZ")!=std::string::npos,
            "Lost the transfer, partner mass or Z mixing");
    for (const std::string boson:{"Z","A.+"}) {
        for (const std::string field:{"ne","e","u","d","b"}) {
            const auto f=sew_neutral_exchange(sm,field,boson);
            const auto ph=sew_neutral_exchange(sm,field,"A.+");
            const R q=evaluate_neutral_exchange(ph,sm,-10000,in).left.weak.tree.real();
            for (R s:{-40000.L,-10000.L,in.mz*in.mz,40000.L,90000.L}) {
                const auto a=evaluate_neutral_exchange(f,sm,s,in);
                const auto b=evaluate_neutral_exchange(f,sm,s,twice);
                const C log(std::log(in.scale*in.scale/std::abs(s)),s>0?pi:0);
                auto chiral=[&](const neutral_result::end& x,const neutral_result::end& y) {
                    scale(x.weak,0,y.weak);
                    const C factor=x.weak.tree*q*q/(16*pi*pi);
                    close(x.photon_double,-2.L*factor,"Photon double pole");
                    close(x.photon_single,(-3.L-2.L*log)*factor,"Photon single pole");
                    close(x.photon_finite,(-8.L-log*(3.L+log))*factor,"Photon finite");
                    if (s<0) close(x.weak.finite.imag(),0,"Spacelike current");
                    if (boson=="Z" && s==in.mz*in.mz) close(x.weak.uv,0,"On-shell Z");
                };
                chiral(a.left,b.left);
                chiral(a.right,b.right);
                if (field=="ne") {
                    close(a.right.weak.finite,0,"Absent right-handed neutrino");
                    if (boson=="A.+") {
                        close(a.left.weak.tree,0,"Absent photon tree");
                        require(std::abs(a.left.weak.finite)>1.e-5L,"Lost induced photon end");
                    }
                }
            }
        }
    }
    // Both off-shell members of a light doublet have equal and
    // opposite UV coefficients. Each member alone can have a pole.
    for (auto boson:{"Z","A.+"}) {
        const auto a=sew_neutral_exchange(sm,"ne",boson);
        const auto b=sew_neutral_exchange(sm,"e",boson);
        for (R s:{-10000.L,40000.L}) {
            const auto x=evaluate_neutral_exchange(a,sm,s,in);
            const auto y=evaluate_neutral_exchange(b,sm,s,in);
            close(x.left.weak.uv+y.left.weak.uv,0,"Doublet UV");
            close(y.right.weak.uv,0,"Singlet UV");
            require(std::abs(x.left.weak.uv)>1.e-5L,"Premature UV cancellation");
        }
    }
}

void charged(const model& sm,ew_inputs in) {
    auto twice=in;
    twice.scale*=2;
    for (bool quarks:{false,true}) {
        const std::string f=quarks?"u":"ne",g=quarks?"d":"e";
        const auto v=sew_charged_exchange(sm,f,g,"W-");
        const auto w=sew_charged_exchange(sm,g,f,"W+");
        const R m2=in.mw*in.mw;
        for (R s:{-40000.L,-10000.L,m2,11000.L,40000.L,90000.L}) {
            const auto x=evaluate_charged_exchange(v,sm,s,in);
            const auto y=evaluate_charged_exchange(w,sm,s,in);
            const auto z=evaluate_charged_exchange(v,sm,s,twice);
            scale(x.left,x.double_coefficient,z.left);
            close(x.left.finite,y.left.finite,"Conjugate finite");
            close(x.left.uv,y.left.uv,"Conjugate UV");
            close(x.left.ir,y.left.ir,"Conjugate IR");
            if (s<0) close(x.left.finite.imag(),0,"Spacelike exchange");
            if (s==m2) close(x.left.uv,0,"On-shell W");
            const R charge=quarks?4.L/9:0;
            const C unit=x.left.tree*in.alpha/(4*pi);
            close(x.double_coefficient,unit*(charge-(s==m2?1:0)),"Charged double pole");
        }
    }
}

// OneLOop 3.4, olo_c0(0,s,0,0,0,80.419^2) at mu=91.188 GeV.
// Probe the master in isolation, before combining it with the vector
// spin sum. The W may occupy either side of the photon.
void triangles(const model& sm,ew_inputs in) {
    const auto w=sew_charged_exchange(sm,"ne","e","W-");
    auto probe=w;
    const std::vector<std::string> masses{"0","0","MW"};
    probe.tree=probe.counterterm=amp_expression("0",masses);
    auto test=[&](R s,C finite,C pole) {
        for (bool reverse:{false,true}) {
            const std::string mass="Rational[6467215561,1000000]";
            const std::string pair=reverse?mass+",0":"0,"+mass;
            probe.vertex=amp_expression("LoopC0[0,LoopS,0,0,"+pair+"]",masses);
            const auto x=evaluate_charged_exchange(probe,sm,s,in);
            close(x.double_coefficient,0,"Triangle double pole");
            close(x.left.ir,pole,"Triangle single pole",1.e-16L);
            close(x.left.finite,finite,"Triangle finite term",1.e-16L);
        }
    };
    // The complete massless exchange has a restricted domain. Probe
    // the triangle's own transfer separately, including exactly zero.
    auto master=[&](const std::string& t,const std::string& lines) {
        probe.vertex=amp_expression("LoopC0[0,"+t+",0,"+lines+"]",masses);
        return evaluate_charged_exchange(probe,sm,11000,in);
    };
    const R logmu=std::log(in.scale*in.scale);
    for (int sign:{-1,0,1}) {
        const auto t="Rational["+std::to_string(sign)+",100000]";
        const R r=sign*1.e-5L;
        // Expand the parameter integral before integrating. The first
        // three moments suffice on both sides of zero at this scale.
        for (auto lines:{"0,0,1","0,1,0"}) {
            const auto x=master(t,lines);
            const R ir=1+r/2+r*r/3;
            close(x.double_coefficient,0,"Regular triangle double pole");
            close(x.left.ir,ir,"Regular triangle single pole",1.e-13L);
            close(x.left.finite,ir*logmu+1+5*r/4+10*r*r/9,"Regular triangle finite",1.e-13L);
        }
        close(master(t,"1,1,1").left.finite,-.5L-r/24-r*r/180,"Equal masses at small transfer");
    }
    close(master("0","0,1,1").left.finite,-1,"Massless first line at zero transfer");
    close(master("0","2,1,1").left.finite,1-2*std::log(2.L),"Unequal masses at zero transfer");
    bool singular=false;
    try { master("0","0,0,0"); } catch (const std::invalid_argument&) { singular=true; }
    require(singular,"Massless singular triangle treated as regular");
    test(-10000,5.36879030486563775e-5L,9.34625814268149046e-5L);
    test(11000,{-6.55856199743825013e-4L,4.26489417834929527e-4L},
               {3.23099306595652801e-5L,2.85599332144526659e-4L});
    test(40000,{-1.52840725421690633e-4L,-9.56674972470173150e-5L},
               {-4.11444486469810005e-5L,7.85398163397448272e-5L});
}

void rejected(const model& sm,ew_inputs in) {
    int count=0;
    auto reject=[&](auto f) {
        try { f(); } catch (const std::invalid_argument&) { ++count; }
    };
    const auto a=sew_neutral_exchange(sm,"ne","A.+");
    const auto b=sew_charged_exchange(sm,"ne","e","W-");
    reject([&]{sew_neutral_exchange(sm,"ne","W-");});
    reject([&]{evaluate_neutral_current(a,sm,in);});
    reject([&]{evaluate_neutral_exchange(a,sm,0,in);});
    reject([&]{evaluate_charged_exchange(b,sm,0,in);});
    reject([&]{evaluate_charged_exchange(b,sm,-10000,{});});
    require(count==5,"Unsupported exchange accepted");
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==2,"Supply the models directory");
    model sm(argv[1],1,"SM",4);
    ew_inputs in;
    in.masses.fill(0);
    in.masses[0]=173;
    in.mw=80.419L;
    neutral(sm,in);
    charged(sm,in);
    triangles(sm,in);
    rejected(sm,in);
    std::cout<<"Neutral and charged exchanges, maximum absolute residual "<<largest<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
