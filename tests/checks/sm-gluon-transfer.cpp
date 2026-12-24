// Compare the full color interference, including both ordered products
// and the singlet. The averaging convention is that of physical beams.
#include "sm_gluon_quark_internal.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#ifdef CHECK_SPINAS_GLUON_TRANSFER
#include "gluon_quark.hpp"
#endif

using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using values=std::array<R,11>;
namespace {
std::vector<int> spins(const std::string& b) {
    if (b=="h") return {0};
    if (b=="A" || b=="G") return {-2,2};
    return {-2,0,2};
}
values interference(const gluon_quark_spin& v) {
    const auto& e=v.ew;
    const auto& q=v.qcd;
    return {v.tree.real(),e.ir.real(),e.ir.imag(),e.finite.real(),e.finite.imag(),
            q.ir.real(),q.ir.imag(),q.finite.real(),q.finite.imag(),q.ir2.real(),q.ir2.imag()};
}

void check(const model& m,std::string pair,std::string field,bool inverse,bool print) {
    const auto cut=pair.find('_');
    if (cut==pair.npos) throw std::invalid_argument("Supply two bosons in physical order");
    const auto a=pair.substr(0,cut),b=pair.substr(cut+1);
    const bool charged=boson_pair_detail::charged(a);
    const auto species=inverse?(charged?m.antiparticle(field):field):field;
    const auto order=inverse?(charged?m.antiparticle(a):a)+b:pair;
    const auto mode=gluon_quark_detail::order(m,order,species);
    const auto in=model_ew_inputs(m);
#ifdef CHECK_SPINAS_GLUON_TRANSFER
    gluon_quark_project::process amp(m,order,species,in);
#else
    gluon_quark amp(m,order,species,in);
#endif
    const R colors=inverse?9:(a=="G"?24:3);
    const auto first=spins(a),second=spins(b);
    const R average=inverse?4:2*first.size();
    const R source_states=inverse?first.size()*second.size()*(b=="G"&&a=="G"?64:8):colors*average;
    for (int energy:{500,800}) for (int factor:{1,2}) {
        const R E=energy,z=energy==500?.4L:-.27L,mu=factor*in.mz;
        // CPT reverses all spin labels. In the neutral channel the
        // conjugate of the first fermion is the fourth fusion leg.
        const R angle=inverse && !charged?-z:z;
#ifdef CHECK_SPINAS_GLUON_TRANSFER
        amp.set_scale(mu);
        amp.set_kinematics(E*E,angle);
        const auto& result=amp.result();
#else
        const auto result=amp.evaluate(E*E,angle,mu);
#endif
        auto write=[&](values xs,int i,int j,int k,int l) {
            if (!print) return;
            std::cout<<"grid\t"<<pair<<'\t'<<field<<'\t'<<energy<<'\t'<<z<<'\t'<<mu
                     <<'\t'<<i<<'\t'<<j<<'\t'<<k<<'\t'<<l;
            for (R x:xs) std::cout<<'\t'<<x;
            std::cout<<'\n';
        };
        values sum{};
        R uv=0;
        for (int i:first) for (int j:{-1,1}) for (int k:second) for (int l:{-1,1}) {
            const auto v=[&]() {
                if (inverse) return result.helicity(-i,-k,charged?-j:-l,charged?-l:-j);
#ifdef CHECK_SPINAS_GLUON_TRANSFER
                return amp.amp(i,j,k,l);
#else
                return result.helicity(i,k,j,l);
#endif
            }();
            for (const auto& x:v)
                uv=std::max(uv,std::abs(x.ew.uv)+std::abs(x.qcd.uv));
            auto data=interference(interfere(v));
            for (unsigned n=0;n<data.size();++n) {
                data[n]/=colors;
                sum[n]+=data[n]/average;
            }
            if (inverse) write(data,j,l,i,k);
            else write(data,i,j,k,l);
        }
        const auto linear=interference(result.sum());
        if (!(sum[0]>0 && uv<1.e-8L*std::sqrt(sum[0])))
            throw std::runtime_error("UV cancellation or Born normalization failed");
        for (unsigned n=0;n<sum.size();++n)
            if (!(std::abs(sum[n]-linear[n]*source_states/(colors*average))<1.e-9L*sum[0]))
                throw std::runtime_error("Color or polarization sum mismatch");
        write(sum,0,0,0,0);
        if (!print) return;
    }
}
} // namespace
int main(int argc,char** argv) try {
    if (argc!=2 && argc!=4 && argc!=5)
        throw std::invalid_argument("Usage: sm-gluon-transfer models [G_A u [inverse]]");
    const model m(argv[1],1,"SM",4);
    std::cout<<std::setprecision(18);
    if (argc==2) {
        check(m,"G_A","u",false,false);
        check(m,"G_G","B",false,false);
        std::cout<<"Gluon transfer projections passed\n";
    } else {
        if (argc==5 && std::string(argv[4])!="inverse") throw std::invalid_argument("Expected inverse");
        check(m,argv[2],argv[3],argc==5,true);
    }
} catch (const std::exception& ex) {
    std::cerr<<ex.what()<<'\n';
    return 1;
}
