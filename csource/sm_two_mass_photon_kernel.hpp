#pragma once
#include "sm_pair_photon_kernel.hpp"
#include <array>

namespace hepcat::sm_loop {

// Two distinct fermion pairs in the neutral channel. Both masses are
// retained in the spin sums, the longitudinal contraction and the Yukawas.
template<class T> struct two_mass_parameters : pair_photon_parameters<T> {
    T beam_mass,mh2,beam_yukawa,final_yukawa;
};

namespace pair_detail {
template<class T,class M,class C> struct two_mass_sewing {
    const two_mass_parameters<T>& p;
    const M unit{C(1),C(0),C(0),C(1)};
    const M nil{C(0),C(0),C(0),C(0)};
    struct ends {
        std::array<M,2> left,right;
    };
    struct source {
        M L,R;
        C scalar;
    };

    // The spin columns are square roots (P+m I)/sqrt(tr P+2m).
    // Keep their common normalization outside the chiral sum.
    ends columns(const M& l,const M& r,T mass,bool incoming) const {
        const auto e=C(mass)*unit;
        return {{l.adj()+e,C(incoming?-1:1)*(l+e)},
                {r.adj()+e,C(incoming?1:-1)*(r+e)}};
    }
    // Sew one more photon at either end. The incoming denominators
    // carry their crossing signs. The two terms remain coherent.
    ends radiation(const ends& v,const M& X,const M& k,T soft,T a,T b) const {
        auto w=v;
        for (int i=0;i<2;++i) {
            const auto q=k.at(1-i),e=X.at(i);
            w.left[i]=C(a)*(v.left[i]*(C(soft)*unit+e*q));
            w.right[i]=C(b)*((C(soft)*unit-q*e)*v.right[i]);
        }
        return w;
    }

    // Contract both beam spinors before attaching the final pair. The
    // dual of each ordered product is twice its two-component adjugate.
    // The scalar insertion instead joins opposite chiralities.
    template<bool emitting>
    source incident(const ends& v,const ends& w,int i,int j,T root,T r) const {
        auto outer=[&](const ends& l,const ends& q,int a,int b) {
            const auto& x=l.left[a];
            const auto& y=q.right[b];
            const auto u=pair_photon_element(x,i,0),t=pair_photon_element(x,i,1);
            const auto s=pair_photon_element(y,0,j),z=pair_photon_element(y,1,j);
            return M{s*u,s*t,z*u,z*t};
        };
        auto prod=[&](int a,int b) {
            if constexpr (emitting) return outer(w,v,a,b)+outer(v,w,a,b);
            else return outer(v,v,a,b);
        };
        const auto l=prod(0,0).adj(),q=prod(1,1);
        const auto az=C(2*p.beam_left)*l+C(2*p.beam_right)*q;
        // P is diagonal in the photon frame, P^2=r. Subtract the
        // longitudinal spinor projection before contracting either end.
        const auto P=M{C(r/root),C(0),C(0),C(root)};
        const auto dot=pair_photon_element(az,0,0)*C(root)+pair_photon_element(az,1,1)*C(r/root);
        const auto Z=C(1/(r-p.mz2))*(az-(C(1/(2*p.mz2))*dot)*P);
        const auto A=C(2*p.beam_charge*p.final_charge/r)*(l+q);
        const auto h=prod(0,1)+prod(1,0);
        const auto H=C(-p.beam_yukawa*p.final_yukawa/(r-p.mh2))*
                     (pair_photon_element(h,0,0)+pair_photon_element(h,1,1));
        return {A+C(p.final_left)*Z,(A+C(p.final_right)*Z).adj(),H};
    }
    M contract(const source& a,const ends& l,const ends& r) const {
        return l.left[0]*(a.L*r.right[0]+a.scalar*r.right[1])
              +l.left[1]*(a.R*r.right[1]+a.scalar*r.right[0]);
    }
    static T product(const M& x,const M& y) {
        T sum{};
        for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
            auto u=pair_photon_element(x,i,j),v=pair_photon_element(y,i,j);
            sum=sum+u.real()*v.real()+u.imag()*v.imag();
        }
        return sum;
    }
};

template<class T> void require_two_mass(const two_mass_parameters<T>& p) {
    if constexpr (std::is_floating_point_v<T>) {
        if (!(p.m>0 && p.beam_mass>0 && std::isfinite(p.s) &&
              p.s>4*p.m*p.m && p.s>4*p.beam_mass*p.beam_mass && p.s!=p.mz2 && p.s!=p.mh2))
            throw std::invalid_argument("Require positive masses and open pairs away from neutral poles");
    }
}
} // namespace pair_detail

template<class T,class Mat,class C=std::complex<T>>
T two_mass_born(const two_mass_parameters<T>& p,T cosine) {
    using std::sqrt;
    pair_detail::require_two_mass(p);
    if constexpr (std::is_floating_point_v<T>)
        if (!(cosine>=-1 && cosine<=1)) throw std::invalid_argument("Invalid Born angle");
    const auto s=p.s,m=p.m,n=p.beam_mass,root=sqrt(s);
    const T u=sqrt(s-4*n*n),v=sqrt(s-4*m*m),pt=v*sqrt((1-cosine)*(1+cosine))/2;
    const Mat beam{C((root+u)/2),C(0),C(0),C((root-u)/2)};
    const Mat Q{C((root+v*cosine)/2),C(pt),C(pt),C((root-v*cosine)/2)};
    const pair_detail::two_mass_sewing<T,Mat,C> alg{p};
    const auto initial=alg.columns(beam.adj(),beam,n,true);
    const auto final=alg.columns(Q,Q.adj(),m,false);
    T sum{};
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
        const auto a=alg.template incident<false>(initial,initial,i,j,root,s);
        const auto value=alg.contract(a,final,final);
        sum=sum+alg.product(value,value);
    }
    const T norm=(root+2*m)*(root+2*n);
    return sum*p.weight/(norm*norm);
}

template<class T,class Mat,class C=std::complex<T>>
pair_photon_terms<T> two_mass_photon_at_angle(const two_mass_parameters<T>& p,
                                           T x,T y,T z,T sine,T phi,bool scaled) {
    using std::cos;
    using std::sin;
    using std::sqrt;
    pair_detail::require_two_mass(p);
    const auto s=p.s,m=p.m,n=p.beam_mass,d=x+y,r=s-d;
    if constexpr (std::is_floating_point_v<T>) {
        if (!(x>0 && y>0 && z>=-1 && z<=1 && sine>=0 && sine<=1 &&
              std::abs(sine*sine+z*z-1)<1.e-11 && std::isfinite(phi) && r>=4*m*m))
            throw std::invalid_argument("Invalid two-mass pair photon kinematics");
        if (r==p.mz2 || r==p.mh2)
            throw std::domain_error("Radiative return to a zero-width neutral pole");
    }
    const T a=x/d,b=y/d,root=sqrt(s),beta=sqrt(1-4*n*n/s),cs=cos(phi),sn=sin(phi);
    T pt2=a*b*r-m*m;
    if constexpr (std::is_floating_point_v<T>) {
        if (pt2<-T(1.e-13)*s) throw std::invalid_argument("Pair outside the Dalitz region");
        if (pt2<0) pt2=0;
    }
    const T pt=sqrt(pt2);
    T plus=1+beta*z,minus=1-beta*z;
    if constexpr (std::is_floating_point_v<T>) {
        const T both=4*n*n/s+beta*beta*sine*sine;
        if (z>=0) minus=both/plus;
        else plus=both/minus;
    }
    const Mat beam=C(root/2)*Mat{C(plus),C(beta*sine)*C(cs,-sn),C(beta*sine)*C(cs,sn),C(minus)};
    const Mat Q{C(b*r/root),C(pt),C(pt),C(root*a)};
    const Mat B{C(a*r/root),C(-pt),C(-pt),C(root*b)};
    const Mat k{C(d/root),C(0),C(0),C(0)};
    const pair_detail::two_mass_sewing<T,Mat,C> alg{p};
    const auto initial=alg.columns(beam.adj(),beam,n,true);
    const auto final=alg.columns(Q,B,m,false);
    pair_photon_terms<T> out{};
    for (int pol=0;pol<2;++pol) {
        const Mat X{C(0),pol?C(0,-1):C(1),pol?C(0,1):C(1),C(0)};
        const auto I=alg.radiation(initial,X,k,-root*beta*sine*(pol?sn:cs),-2/plus,-2/minus);
        const auto F=alg.radiation(final,X,k,pol?T(0):-2*pt,1/a,1/b);
        for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
            const auto in=alg.template incident<true>(initial,I,i,j,root,r);
            const auto bare=alg.template incident<false>(initial,initial,i,j,root,s);
            const auto first=C(p.beam_charge)*alg.contract(in,final,final);
            const auto last=C(p.final_charge)*(alg.contract(bare,F,final)+alg.contract(bare,final,F));
            out.initial=out.initial+alg.product(first,first);
            out.final=out.final+alg.product(last,last);
            out.interference=out.interference+2*alg.product(first,last);
            out.total=out.total+alg.product(first+last,first+last);
        }
    }
    const T beam_norm=root+2*n;
    const T norm=beam_norm*beam_norm*(b*r/root+root*a+2*m)*(a*r/root+root*b+2*m);
    const T weight=p.weight/(scaled?norm:norm*d*d);
    return {weight*out.initial,weight*out.final,weight*out.interference,weight*out.total};
}

template<class T,class Mat,class C=std::complex<T>>
pair_photon_terms<T> two_mass_photon_kernel(const two_mass_parameters<T>& p,
                                            T x,T y,T z,T phi,bool scaled=false) {
    using std::sqrt;
    return two_mass_photon_at_angle<T,Mat,C>(p,x,y,z,sqrt((1-z)*(1+z)),phi,scaled);
}
} // namespace hepcat::sm_loop
