// Compile from a generated four-gluon or gluon-quark SPINAS project.
// The virtual samples come entirely from the exported numerical kernel.
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <string>
std::string hc_key,hc_field;
#include "gluon_virtual.hpp"
#include "gluon_jets.hpp"

namespace jets=hepcat::sm_loop::gluon_jets;

int main(int argc,char** argv) try {
    using namespace hepcat::sm_loop;
    if (argc!=4) throw std::invalid_argument("Supply models, incident fields and first daughter");
    const hepcat::model sm(argv[1],1,"SM",4);
    hc_key=argv[2]; hc_field=argv[3];
    long double roots,z,mu;
    const auto scale=model_ew_inputs(sm).scale;
    unsigned count=0;
    std::cout<<std::setprecision(18);
    while (std::cin>>roots>>z>>mu) {
        if (!(std::abs(mu-scale)<1.e-10L)) throw std::invalid_argument("Scale mismatch");
        const auto v=gluon_virtual(sm,roots,z);
        std::cout<<"Virtual "<<v.born<<' '<<v.ew_double<<' '<<v.ew_single<<' '<<v.ew_finite
                 <<' '<<v.qcd_double<<' '<<v.qcd_single<<' '<<v.qcd_finite;
#ifdef HC_FOUR_GLUON
        const jets::settings s{roots,.8L,model_alpha_s(sm),mu,mu};
        const auto c=jets::counterterm(s,z,v);
        if (!count) {
            const auto h=jets::hard(s);
            const auto result=jets::inclusive(s,z,v,h.value);
            std::cerr<<std::setprecision(17)<<"Slicing "<<jets::mean_born(s)<<' '
                     <<jets::mean_counterterm(s)<<' '<<h.value<<' '<<h.error<<' '<<result<<std::endl;
        }
        if (!(std::abs(v.qcd_double+c.ir2)+std::abs(v.qcd_single+c.ir)<1.e-9L*v.born))
            throw std::runtime_error("IR cancellation failed");
#else
        const auto casimirs=std::array<long double,4>{hc_key[0]=='G'?3.L:0.L,hc_key.back()=='G'?3.L:0.L,4.L/3,4.L/3};
        auto check=casimirs;
        unsigned l=0;
        for (int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
            const auto insertion=v.color[l++]/v.born;
            check[i]+=insertion;
            check[j]+=insertion;
        }
        for (auto x:check) if (!(std::abs(x)<1.e-10L))
            throw std::runtime_error("Color conservation failed");
#endif
        std::cout<<std::endl;
        ++count;
    }
    if (!count || !std::cin.eof()) throw std::invalid_argument("Missing kinematic sample");
} catch (const std::exception& x) {
    std::cerr<<x.what()<<std::endl;
    return 1;
}
