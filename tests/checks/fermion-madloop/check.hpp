#pragma once

#include "sm_fermion_loop.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

// The model and its convention changes are references for validation only.
// Nothing in the production libraries includes this file.
namespace madloop_fermion_test {
using namespace hepcat::sm_loop;
using Real=long double;
using Fields=std::array<ew_term,5>;
using Point=std::array<Real,7>;

// Real part of the finite B(s;n^2,b) in README.md from log antiderivatives.
// Work with the roots of the quadratic, including open decay channels.
inline Real bubble(Real s,Real n2,Real b,Real u) {
    if (n2==0) return 2+std::log(u/b)+(b-s)/s*std::log(std::abs(1-s/b));
    const Real a=(s+n2-b)/(2*s), d2=n2/s-a*a;
    if (d2>0) {
        const Real d=std::sqrt(d2);
        auto integral=[&](Real y) {
            return y*(std::log(y*y+d2)-2)+2*d*std::atan(y/d);
        };
        return std::log(u/s)-integral(1-a)+integral(-a);
    }
    auto root=[](Real x) {
        if (x==1 || x==0) return Real(0);
        if (x>1 || x<0) return std::log(std::abs(x))+(1-x)*std::log1p(-1/x);
        return x*std::log(x)+(1-x)*std::log1p(-x);
    };
    const Real big=a+std::copysign(std::sqrt(-d2),a);
    return 2+std::log(u/s)-root(big)-root(n2/(s*big));
}

inline Fields convert(const hepcat::model& sm,const Point& point,bool top) {
    const auto [mt,mh,mw,mz,mu,ainv,mb]=point;
    ew_inputs p;
    p.mw=mw; p.mz=mz; p.mh=mh; p.scale=mu; p.alpha=1/ainv;
    p.masses={mt,mb};
    const fermion_loop calc(sm,p,.118L);
    const auto ew=calc.on_shell(top?"t":"b",fermion_sector::electroweak);
    const auto qcd=calc.on_shell(top?"t":"b",fermion_sector::qcd);
    const Real m=top?mt:mb, n=top?mb:mt;
    Fields expected;
    expected[0]=ew.mass; expected[1]=ew.left; expected[2]=ew.right;
    expected[3]={-qcd.mass.uv,-qcd.mass.ir,-qcd.mass.finite}; // coefficient of i in -i dm
    expected[4]={qcd.mass.uv/m,qcd.mass.ir/m,qcd.mass.finite/m};

    const Real w=mw*mw,z=mz*mz,s=m*m,u=mu*mu,sw2=1-w/z;
    const Real loop=p.alpha/(4*std::acos(-1.L));
    // Same change of the canceled one-point function as for M_W^2,
    // with one power of the mass instead of two.
    const Real k=m*loop/(8*sw2*w);
    expected[0].uv+=k*(2*w+z);
    expected[0].finite+=k*(2*w*(1+std::log(u/w))+z*(1+std::log(u/z)));

    // W and Z open-end conversions derived in README.md.
    const Real t3=top?.5L:-.5L, charge=top?2.L/3:-1.L/3;
    const Real zl=(t3-charge*sw2)/std::sqrt(sw2*(1-sw2));
    const Real zr=-charge*sw2/std::sqrt(sw2*(1-sw2));
    for (unsigned part=0;part<2;++part) {
        const Real bw=part?bubble(s,n*n,w,u):1, bz=part?bubble(s,s,z,u):1;
        auto tad=[&](Real a) { return a?a*(1+part*std::log(u/a)):0; };
        for (unsigned index:{1u,2u}) {
            const Real g=index==1?zl:zr;
            const Real W=index==1?((s-n*n-w)*bw-tad(n*n))/(2*sw2*w):0;
            const Real Z=(g*g*(-z*bz-tad(s))+zl*zr*(z*bz-tad(z)+tad(s)))/z;
            const Real delta=loop*(W+Z);
            if (part) expected[index].finite+=delta;
            else expected[index].uv+=delta;
        }
    }
    return expected;
}

inline void inspect(const hepcat::model& sm,const std::filesystem::path& file,bool doublet) {
    std::ifstream rows(file);
    std::string text;
    const std::string columns=doublet?"alpha_inv,mb,":"alpha_inv,";
    if (!std::getline(rows,text) || text!="mt,mh,mw,mz,mu,"+columns+"parameter,pole00,pole10,pole11,finite")
        throw std::runtime_error("Missing MadLoop reference "+file.string());
    constexpr const char* fields[]={"TMASS_UV_EW","TWCFT_UV_EW_L","TWCFT_UV_EW_R",
                                    "TMASS_UV","UV_YUK_T","DMB_BMASS_UV_EW","BWCFT_UV_EW_L",
                                    "BWCFT_UV_EW_R","BMASS_UV","UV_YUK_B"};
    unsigned count=0;
    Real largest=0;
    Point previous{};
    Fields expected{};
    while (std::getline(rows,text)) {
        std::replace(text.begin(),text.end(),',',' ');
        std::istringstream input(text);
        Point point{};
        for (unsigned i=0;i<(doublet?7:6);++i) input>>point[i];
        Real off,partial,total,finite;
        std::string field;
        const auto channel=count%(doublet?10:5);
        if (!(input>>field>>off>>partial>>total>>finite) || field!=fields[channel] || (channel && previous!=point))
            throw std::runtime_error("Malformed MadLoop row");
        if (channel%5==0) {
            previous=point;
            expected=convert(sm,point,channel==0);
        }
        const auto& x=expected[channel%5];
        auto compare=[&](Real actual,Real ref) {
            const auto difference=std::abs(actual-ref);
            if (!(difference<5.e-11L*std::max(std::abs(ref),.001L)+
                    (channel>=5 && channel<=7 ? 5.e-12L : 0))) {
                std::cerr<<"MB="<<point[6]<<" "<<field<<" converted "<<actual<<" MadLoop "<<ref<<'\n';
                throw std::runtime_error("MadLoop quark counterterm mismatch");
            }
            largest=std::max(largest,difference);
        };
        // Some nonzero-bottom terms persist even with both switches off.
        // Only the full pole in this restriction has an unambiguous meaning.
        if (doublet) {
            if (channel==5 && (off==0 || off!=total))
                throw std::runtime_error("Unexpected bottom mass switch behavior");
            if ((channel==6 || channel==7) && (off==0 || total==partial))
                throw std::runtime_error("Missing bottom field switch control");
            compare(x.uv+x.ir,total);
        } else {
            if (off!=0) throw std::runtime_error("Cannot separate top poles");
            compare(x.uv,partial);
            compare(x.ir,total-partial);
        }
        compare(x.finite.real(),finite);
        ++count;
    }
    if (count!=(doublet?30:20)) throw std::runtime_error("Incomplete MadLoop counterterm set");
    std::cout<<"MadLoop "<<(doublet?"doublet":"top")<<" masses, chiral fields and QCD Yukawa, "
             <<(doublet?2:3)*count<<" components, max absolute error "<<largest<<'\n';
}
} // namespace madloop_fermion_test

inline void check_fermion_madloop(const hepcat::model& sm, const std::filesystem::path& directory) {
    madloop_fermion_test::inspect(sm,directory/"top.csv",false);
    madloop_fermion_test::inspect(sm,directory/"doublet.csv",true);
}
