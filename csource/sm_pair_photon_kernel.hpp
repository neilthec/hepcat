#pragma once

// This header also travels with the stand-alone SPINAS export.
#include <cmath>
#include <complex>
#include <stdexcept>
#include <type_traits>

namespace hepcat::sm_loop {

template<class T> struct pair_photon_parameters {
    T s,m,mz2;
    T beam_charge,final_charge; // signed, including the electric coupling
    T beam_left,beam_right,final_left,final_right;
    T weight; // final colors times initial spin average
};

template<class T> struct pair_photon_terms {
    T initial,final,interference,total;
};

template<class Mat> auto pair_photon_element(const Mat& m,int i,int j) {
    return m.get(i,j);
}

// All momenta are two by two spinor products in the photon frame. Mat
// uses row-major order, at(0) returns the matrix and at(1) its adjugate.
// C may instead be a pair of exact algebra nodes, for symbolic output.
template<class T,class Mat,class C=std::complex<T>>
pair_photon_terms<T> pair_photon_kernel(const pair_photon_parameters<T>& p,
                                        T x,T y,T z,T phi,bool scaled=false) {
    using std::cos;
    using std::sin;
    using std::sqrt;
    const auto s=p.s,m=p.m,d=x+y,r=s-d;
    const bool neutral=p.beam_charge==0;
    if constexpr (std::is_floating_point_v<T>) {
        if (!(x>0 && y>0 && z>=-1 && z<=1 && std::isfinite(phi) && r>=4*m*m))
            throw std::invalid_argument("Invalid pair photon kinematics");
        if (!neutral && (r==p.mz2 || (!scaled && (z==-1 || z==1))))
            throw std::domain_error("Point on a radiative return or beam collinear pole");
    }
    const T root=sqrt(s),a=x/d,b=y/d;
    T pt2=a*b*r-m*m;
    if constexpr (std::is_floating_point_v<T>) {
        if (pt2<-T(1.e-13)*s)
            throw std::invalid_argument("Pair photon point outside the Dalitz region");
        if (pt2<0) pt2=0;
    }
    const T pt=sqrt(pt2),u=sqrt((1-z)*(1+z)),cs=cos(phi),sn=sin(phi);
    const Mat Q{C(b*r/root),C(pt),C(pt),C(root*a)};
    const Mat B{C(a*r/root),C(-pt),C(-pt),C(root*b)};
    const Mat k{C(d/root),C(0),C(0),C(0)};
    const Mat unit{C(1),C(0),C(0),C(1)};
    // The columns obey U_i U_i^dagger = p_(1-i), U_i U_(1-i)^dagger = m.
    // The minus sign of the second antiparticle column is included below.
    const T norm=1/sqrt((b*r/root+root*a+2*m)*(a*r/root+root*b+2*m));
    const Mat q[]={Q.adj()+C(m)*unit,Q+C(m)*unit};
    const Mat t[]={B.adj()+C(m)*unit,B+C(m)*unit};
    const C phase{cs,sn},back{cs,-sn};
    const auto charge=p.beam_charge*p.final_charge;
    const T fs=scaled?u:1/d;
    const T is=scaled || neutral?T(1):1/(d*u);
    T initial{},final{},interference{},total{};
    for (int h=0; h<2; ++h) {
        const T beam=h?p.beam_right:p.beam_left;
        if (neutral && beam==0) continue;
        // The two beam helicities have opposite orientations.
        const T sign=h?-1:1;
        const Mat A=C(root)*Mat{C(u),C(sign-z)*back,-C(sign+z)*phase,C(-u)};
        T ci[2],cf[2];
        for (int i=0; i<2; ++i) {
            const T neutral_product=beam*(i?p.final_right:p.final_left);
            const T spin=(i?-norm:norm);
            ci[i]=neutral?T(0):spin*is*p.beam_charge*(charge/r+neutral_product/(r-p.mz2));
            cf[i]=spin*fs*p.final_charge*(charge/s+neutral_product/(s-p.mz2));
        }
        for (int pol=0; pol<2; ++pol) {
            // Real transverse basis, so no external reference spinors.
            const C upper=pol?C(0,-1):C(1),lower=pol?C(0,1):C(1);
            const Mat X{C(0),upper,lower,C(0)};
            const T proj=pol?sn:cs;
            // Sew k to both incident ends. Multiply by d sin(theta)
            // BEFORE evaluation to cancel (1 +/- z) between the spinors
            // and the end denominators. This also gives both endpoint limits.
            const T soft=4*s*proj;
            const Mat incoming{C(4*r*u*proj),C(sign-z)*(C(soft)*back-C(2*d)*upper),
                     C(sign+z)*(C(2*d)*lower-C(soft)*phase),C(-soft*u)};
            const Mat recoil=C(pol?T(0):-2*pt)*unit;
            Mat first=C(0)*unit,last=C(0)*unit;
            for (int i=0; i<2; ++i) {
                const Mat emit=recoil+X.at(i)*k.at(1-i);
                const Mat absorb=recoil-k.at(1-i)*X.at(i);
                const Mat outgoing=C(1/a)*(emit*A.at(i))+C(1/b)*(A.at(i)*absorb);
                if (!neutral)
                    first=first+C(ci[i])*(q[i]*incoming.at(i)*t[i]);
                last=last+C(cf[i])*(q[i]*outgoing*t[i]);
            }
            auto dot=[](C v,C w){return v.real()*w.real()+v.imag()*w.imag();};
            auto accumulate=[&](C v,C w) {
                initial=initial+dot(v,v);
                final=final+dot(w,w);
                interference=interference+2*dot(v,w);
                total=total+dot(v+w,v+w);
            };
            for (int i=0; i<2; ++i) for (int j=0; j<2; ++j)
                accumulate(pair_photon_element(first,i,j),pair_photon_element(last,i,j));
        }
    }
    return {initial*p.weight,final*p.weight,interference*p.weight,total*p.weight};
}

} // namespace hepcat::sm_loop
