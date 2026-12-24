// This point probe uses the same kernel as the emitted quark-leptons
// process. Its default checks replay the corresponding symbolic terms.
#include "sm_quark_leptons.hpp"
#include <iomanip>
#include <iostream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using values=std::array<R,9>;

values coefficients(R b,ct_value e,ct_value q) {
    return {b,e.ir.real(),e.ir.imag(),e.finite.real(),e.finite.imag(),
            q.ir.real(),q.ir.imag(),q.finite.real(),q.finite.imag()};
}

void check(const model& sm,const std::string& q,const std::string& f,bool grid) {
    auto in=model_ew_inputs(sm);
    const bool chiral=sm.particle(f).mass=="0";
    for (int factor:{1,2}) {
        in.scale=factor*in.mz;
        quark_leptons p(sm,q,f,in);
        for (int energy:{500,800}) {
            const R s=energy*energy,z=energy==500?.4L:-.27L;
            const auto event=p.evaluate(s,z);
            auto write=[&](values x,int i,int j,int k,int l) {
                if (!grid) return;
                std::cout<<"grid\t"<<q<<'\t'<<f<<'\t'<<energy<<'\t'<<z<<'\t'<<in.scale
                    <<'\t'<<i<<'\t'<<j<<'\t'<<k<<'\t'<<l;
                for (auto v:x) std::cout<<'\t'<<v;
                std::cout<<'\n';
            };
            R norm=0;
            unsigned slot=0;
            for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) for (int l:{-1,1}) {
                const auto& a=event.amplitudes.at(slot++);
                if (chiral && (k!=-1 || l!=1)) {
                    if (a.born!=0) throw std::runtime_error("Wrong neutrino helicity");
                    continue;
                }
                const auto b=a.born;
                norm+=b*b/12;
                write(coefficients(b*b/3,(2*b/3)*a.ew,(2*b/3)*a.strong),i,j,k,l);
                if (!grid && i==-1 && j==1 && k==-1 && l==1) {
                    for (std::string name:{"born","ew","qcd"}) {
                        const auto expr=quark_lepton_coefficient(sm,q,f,{i,j,k,l},name);
                        const auto actual=evaluate_pair_nlo_expression(expr,sm,in,s,z,model_alpha_s(sm));
                        if (name=="born") {
                            if (!(std::abs(actual.tree+actual.finite-b)<1.e-9L*std::sqrt(event.born)))
                                throw std::runtime_error("Born replay mismatch");
                        } else {
                            const auto& expected=name=="ew"?a.ew:a.strong;
                            const auto error=std::abs(actual.ir-expected.ir)+std::abs(actual.finite-expected.finite);
                            if (!(error<1.e-9L*std::sqrt(event.born)))
                                throw std::runtime_error("Symbolic replay mismatch in "+name);
                        }
                    }
                }
            }
            if (!(event.born>0 && std::abs(event.born-norm)<1.e-14L*event.born))
                throw std::runtime_error("Wrong quark spin/color normalization");
            write(coefficients(event.born,event.ew,event.strong),0,0,0,0);
            if (!grid) return;
        }
    }
}

int main(int argc,char** argv) try {
    if (argc!=2 && argc!=4) throw std::invalid_argument("Usage: sm-quark-leptons models [quark lepton]");
    const model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(18);
    if (argc==4) check(sm,argv[2],argv[3],true);
    else {
        check(sm,"u","e",false);
        check(sm,"b","ne",false);
        std::cout<<"Quark annihilation checks passed\n";
    }
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
