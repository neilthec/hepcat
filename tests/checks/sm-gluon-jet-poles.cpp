// Run against the unmodified gluon_quark.hpp from a gluon-pair
// export. Start a separate test process per channel, like run_hosts.py.
#include <algorithm>
#include <cmath>
#include <iostream>
#include "model.hpp"
#include "sm_ew.hpp"

#define HC_GLUON_QUARK
#define HC_FINAL_GLUON
#ifdef TEST_ANNIHILATION
#define HC_BOSON_INVERSE sign_of_angle
int sign_of_angle;
long double hc_virtual_ratio;
#endif
double hc_cut=.8,hc_pt=10,hc_radius=.4,hc_ds=.001,hc_dc=.000001;
bool hc_is_g[4],hc_is_q[4],hc_is_tag_photon[4];
unsigned hc_order[4];
std::string hc_field,hc_key;
#include "sm_loop_hosts/particle/gluon_final.hpp"

int main(int argc,char** argv) try {
    using namespace hepcat;
    using namespace hepcat::sm_loop;
    using namespace massive_ir;
    if (argc!=8) throw std::invalid_argument("models source_pair source_field in1 in2 out1 out2");
    model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    hc_key=argv[2];
    hc_field=argv[3];
    channel c{500,in.scale,10,{},{},in.alpha,model_alpha_s(sm)};
    for (unsigned i=0;i<4;++i) {
        const std::string f=argv[i+4];
        hc_is_g[i]=f=="G";
        hc_is_tag_photon[i]=f=="A";
        hc_is_q[i]=f.size()==1 && f.find_first_of("udcsbtUDCSBT")!=f.npos;
        if (hc_is_g[i] || hc_is_tag_photon[i]) continue;
        c.masses[i]=boson_pair_detail::mass(sm,in,f);
    }
#ifdef TEST_ANNIHILATION
    const bool charged=hc_key[0]=='W';
    hc_order[0]=charged?2:3;
    hc_order[1]=5-hc_order[0];
    hc_order[2]=0;
    hc_order[3]=1;
    sign_of_angle=charged?1:-1;
    hc_virtual_ratio=16.L*(hc_key=="GG"?16:hc_key=="GA"?2:hc_key=="Gh"?1:3)/36;
#endif
    R largest=0;
    for (R z:{.4L,-.27L}) {
        const auto v=gluon_virtual(sm,c.roots,z);
        if (!(v.born>0)) throw std::runtime_error("No Born");
        const born_point k(c,z);
        const gluon_final jet(sm,k,v);
        const R err=(std::abs(jet.double_pole+v.qcd_double)+std::abs(jet.sum.pole+v.qcd_single))/v.born;
        if (!std::isfinite(err+jet.sum.finite)) throw std::runtime_error("Nonfinite result");
        largest=std::max(largest,err);
        if (hc_is_g[0] && !std::isfinite(jet.remainder(4,772,[](auto){return 0.L;})))
            throw std::runtime_error("Invalid initial-state convolution");
    }
    std::cout<<hc_key<<" "<<hc_field<<" "<<largest<<"\n";
    return largest<1.e-7L?0:1;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 2;
}
