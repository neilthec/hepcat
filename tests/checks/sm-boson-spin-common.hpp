#pragma once
#include "sm_counterterms.hpp"
#include <iostream>
#include <vector>
#include <tuple>
#include <array>
#include <stdexcept>
namespace {
using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;
using dir=std::filesystem::path;
using key=std::tuple<std::string,std::string,int>;
using spins=std::array<int,4>;
R uv{},soft{},scale{},signed_error{},external_error{},export_error{};
void compare(C v,C expected,R& largest,R bound,const std::string& name,R norm=1) {
    const auto error=std::abs(v-expected)/norm;
    if (!(error<=bound)) {
        std::cerr<<name<<", got "<<v<<", expected "<<expected<<", difference "<<error<<'\n';
        throw std::runtime_error("Charged-pair check failed");
    }
    largest=std::max(largest,error);
}
std::vector<int> incident(const std::string& x) {
    if (x=="A.+" || x=="G.+") return {-2,2};
    if (x!="h") return {-2,0,2};
    return {0};
}
R angle(int energy) {
    switch (energy) {
        case 300:
        case 400:return .3L;
        case 500:return -.4L;
        case 800:return .27L;
    }
    throw std::runtime_error("Unknown scattering energy");
}
// The outgoing species are crossed when forming the charge products.
C soft_factor(const std::array<R,4>& m,const std::array<R,4>& q,
              const std::array<R,4>& energy,R z) {
    const R pi=std::acos(-1.L);
    std::array<R,4> p{};
    const R angles[4][4]={{1,-1,z,-z},{-1,1,-z,z},{z,-z,1,-1},{-z,z,-1,1}};
    C sum{};
    for (int i=0;i<4;++i) {
        if (!q[i]) continue;
        p[i]=std::sqrt(energy[i]*energy[i]-m[i]*m[i]);
        sum+=q[i]*q[i];
        for (int j=0;j<i;++j) if (q[j]) {
            const auto r=(energy[i]*energy[j]-p[i]*p[j]*angles[i][j])/(m[i]*m[j]);
            const auto h=C(std::acosh(r),((i<2)==(j<2))?-pi:0.L)/std::sqrt(1-1/(r*r));
            sum+=2*q[i]*q[j]*h;
        }
    }
    return -sum/(16*pi*pi);
}

} // namespace
