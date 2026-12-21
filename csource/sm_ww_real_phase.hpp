#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {

// The incident pair and final pair may have different masses. The photon
// is along +z in the beam c.m. frame. z,phi locate beam one. In the pair
// rest frame, c is the cosine between the photon and the first outgoing
// particle, with azimuth zero.
template<class T> struct radiative_pair_point {
    std::array<std::array<T,4>,5> momenta;
    T jacobian;  // d Phi_3 / (dr dz dc dphi) after integrating the overall azimuth
};

template<class T>
radiative_pair_point<T> radiative_pair(T beam_mass,T final_mass,T energy,T r,T c,T z,T phi) {
    if (!(beam_mass>=0 && final_mass>=0 && energy>2*beam_mass && energy>2*final_mass &&
          std::isfinite(energy) && r>0 && r<1 && std::abs(c)<=1 && std::abs(z)<=1 &&
          std::isfinite(phi)))
        throw std::invalid_argument("Invalid radiative pair phase space");
    const T maximum=(energy-2*final_mass)*(energy+2*final_mass)/(2*energy);
    const T k=r*maximum;
    const T q=std::sqrt((1-r)*(energy/2-final_mass)*(energy/2+final_mass));
    const T mass=2*std::hypot(q,final_mass);
    const T E=energy-k;
    const T p=std::sqrt((energy/2-beam_mass)*(energy/2+beam_mass));
    const T pt=p*std::sqrt((1-z)*(1+z));
    const T x=q*std::sqrt((1-c)*(1+c));
    const T v=q*c/mass;
    radiative_pair_point<T> result;
    auto& a=result.momenta;
    a[0]={energy/2,pt*std::cos(phi),pt*std::sin(phi),p*z};
    a[1]={energy/2,-a[0][1],-a[0][2],-a[0][3]};
    a[2]={E/2-k*v,x,0,E*v-k/2};
    a[3]={E/2+k*v,-x,0,-E*v-k/2};
    a[4]={k,0,0,k};
    const T pi=std::acos(T(-1));
    result.jacobian=maximum*k*q/(128*pi*pi*pi*pi*mass);
    return result;
}

// Soft limit of E_gamma^2 |M_real|^2 / |M_Born|^2 after summing
// photon helicities. Both pairs have charges (-e,+e) in physical order.
// The two terms are the projections transverse to the photon direction.
template<class T>
T ww_real_soft(T beam_mass,T final_mass,T energy,T e,T c,T z,T phi) {
    if (!(beam_mass>0 && final_mass>0 && energy>2*beam_mass && energy>2*final_mass &&
          std::isfinite(energy) && std::isfinite(e) && std::abs(c)<=1 && std::abs(z)<=1 &&
          std::isfinite(phi)))
        throw std::invalid_argument("Invalid radiation limit");
    const auto projection=[&](T m,T u) {
        const T t=2*m/energy;
        const T b2=(1-t)*(1+t), sine2=(1-u)*(1+u);
        return std::sqrt(b2*sine2)/(t*t+b2*sine2);
    };
    const T i=projection(beam_mass,z),f=projection(final_mass,c);
    const T x=i*std::cos(phi)-f,y=i*std::sin(phi);
    return 4*e*e*(x*x+y*y);
}

// The general SPINAS tree export uses all-incoming labels for the
// massive spin indices and the photon. Cross the outgoing states once.
inline std::array<int,5> ww_real_spins(std::array<int,5> physical) {
    for (int i=0;i<2;++i)
        if (physical[i]!=-1 && physical[i]!=1)
            throw std::invalid_argument("Invalid incoming helicity");
    for (int i=2;i<5;++i) {
        if (physical[i]!=-2 && physical[i]!=2 && !(i<4 && physical[i]==0))
            throw std::invalid_argument("Invalid final-state helicity");
        physical[i]=-physical[i];
    }
    return physical;
}

} // namespace hepcat::sm_loop
