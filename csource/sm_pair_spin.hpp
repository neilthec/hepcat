#pragma once
#include <array>
#include <utility>

namespace hepcat::sm_loop::pair_detail {

// Products of a two-component momentum and its adjugate. Row spinors
// below are already conjugated. The scattering plane has azimuth zero.
template<class T> struct dyad {
    T a{},b{},c{},d{};
    dyad adj() const {return {d,-b,-c,a};}
    dyad at(int chirality) const {return chirality?adj():*this;}
    friend dyad operator+(dyad x,dyad y){return {x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d};}
    friend dyad operator-(dyad x,dyad y){return {x.a-y.a,x.b-y.b,x.c-y.c,x.d-y.d};}
    friend dyad operator*(T x,dyad y){return {x*y.a,x*y.b,x*y.c,x*y.d};}
    friend dyad operator*(dyad x,dyad y){
        return {x.a*y.a+x.b*y.c,x.a*y.b+x.b*y.d,x.c*y.a+x.d*y.c,x.c*y.b+x.d*y.d};
    }
};

// Dual basis from det(k)=k11 k22-k12 k21. The contraction with the
// second basis includes the factor two in the spinor completeness rule.
template<class T,class F> T trace(F fn) {
    const dyad<T> a{1,0,0,0},b{0,1,0,0},c{0,0,1,0},d{0,0,0,1};
    return 2*(fn(a,d)+fn(d,a)-fn(b,c)-fn(c,b));
}

template<class T> struct spin {
    using mat=dyad<T>;
    T energy,mass,k,cs,sn,large,small;
    int beam,h,j;
    mat p,L,Q,P;
    T a,b,c,d;
    std::array<T,2> l,r;

    spin(T root,T m,T momentum,T cosine_half,T sine_half,T big,T little,
         int first,int fermion,int anti)
        :energy(root),mass(m),k(momentum),cs(cosine_half),sn(sine_half),
         large(big),small(little),beam(first),h(fermion),j(anti) {
        p={energy,0,0,0};
        L={energy,0,0,energy};
        const T z=k*(cs*cs-sn*sn),x=2*k*cs*sn;
        Q={energy/2+z,x,x,energy/2-z};
        P=Q-L;
        a=h<0?-sn:cs; b=h<0?cs:sn;
        c=j<0?-sn:cs; d=j<0?cs:sn;
        l={h<0?large:small,h<0?small:large};
        r={j>0?large:small,j>0?-small:-large};
    }
    // The incident spinor normalization contributes one sqrt(s).
    T upper(mat x) const {return energy*(beam?-x.c:x.b);}
    T lower(int i,int o,mat x) const {
        return l[o]*r[i]*(a*(x.a*c+x.b*d)+b*(x.c*c+x.d*d));
    }
    T current(int i) const {
        return trace<T>([&](mat x,mat y){return upper(x.at(beam))*lower(i,i,y.at(i));});
    }
    T momentum(int i) const {
        return h==j?upper(P.at(beam))*l[1-i]*r[i]:T(0);
    }

    // Each moment is linear in the ordered list (1,k). Evaluate its
    // two slots separately on the constant, chords and dual dyads.
    // This is a polynomial contraction, with no kinematic fitting.
    struct slot { T unit; mat k; };
    template<class F> void moments(int n,bool cross,F fn) const {
        // Removing the first fermion drops -p, removing the second
        // leaves just -L. Indices refer to the remaining shifts.
        const mat end=cross?T(-1)*Q:P, transfer=T(-1)*L;
        const std::array<mat,3> shifts=n==4 ? std::array<mat,3>{T(-1)*p,transfer,end}
                                           : std::array<mat,3>{transfer,end,mat{}};
        const slot one{1,{}};
        fn(0,0,one,one);
        for(int i=1;i<n;++i) {
            const slot x{0,shifts[i-1]};
            fn(i,0,x,one);
            fn(0,i,one,x);
            for(int t=1;t<n;++t) fn(i,t,x,{0,shifts[t-1]});
        }
    }
    // 4,3,2 denote the complete integral, the integral after removing
    // the first fermion denominator, and the two-vector bubble.
    template<class Sink> void sew(int i,int o,bool cross,T mu,T invU,T invV,
                                    bool massiveU,bool massiveV,Sink& out) const {
        const auto H=cross?Q:P;
        const T sign=cross?-1:1;
        const int b0=beam;
        const bool same=i==o;
        auto R=[&](slot z){return z.unit*H+sign*z.k;};
        auto integrate=[&](int n,auto fn) {
            moments(n,cross,[&](int a,int b,slot x,slot y){out(n,a,b,fn(x,y));});
            out(n,-1,-1,trace<T>([&](mat x,mat y){return fn(slot{0,x},slot{0,y});}));
        };
        // r=p-k and R=P+k (or Q-k). Opposite chiral labels at the
        // second fermion link give its mass instead of its momentum.
        integrate(4,[&](slot x,slot y){
            const mat u=(x.unit*p-x.k).at(1-b0);
            const mat v=same?R(y).at(1-i):mat{mu*y.unit,0,0,mu*y.unit};
            return trace<T>([&](mat A,mat B) {
                return trace<T>([&](mat C,mat D) {
                    const mat right=cross?D:B,left=cross?B:D;
                    return upper(C.at(b0)*u*A.at(b0))*lower(i,o,left.at(o)*v*right.at(i));
                });
            });
        });
        if (!massiveU && !massiveV) return;
        // One longitudinal insertion on the massless line gives -r².
        // At the other end write U=R-P and V=R-Q. In the crossed
        // product these two insertions interchange and reverse sign.
        // Keep R² as d3 + mu² before the transverse average in D.
        for (int n:{2,3}) {
            const T unit=n==3?1:0, sq=n==3?mu*mu:T(1);
            auto single=[&](bool right,slot y) {
                const mat v=R(y);
                return trace<T>([&](mat X,mat Y) {
                    T t{};
                    if(same) {
                        t=sq*y.unit*lower(i,o,Y.at(i));
                        if(right) t=t-unit*mass*lower(1-i,o,Y.at(i)*v.at(1-i));
                        else t=t-unit*mass*lower(i,1-o,v.at(1-i)*Y.at(i));
                    } else if (n==3) {
                        if(right) t=mu*(lower(i,o,Y.at(o)*v.at(i))
                                       -mass*y.unit*lower(1-i,o,Y.at(o)));
                        else t=mu*(lower(i,o,v.at(o)*Y.at(i))
                                       -mass*y.unit*lower(i,1-o,Y.at(i)));
                    }
                    return upper(X.at(b0))*t;
                });
            };
            integrate(n,[&](slot x,slot y){
                T z{};
                if(massiveU) z=z+invU*single(!cross,y);
                if(massiveV) z=z+invV*single(cross,y);
                z=sign*x.unit*z;
                if(!massiveU || !massiveV) return z;
                const mat v=R(y),id{y.unit,0,0,y.unit};
                T w;
                if(same) {
                    w=sq*(lower(i,o,v.at(i))-mass*(lower(i,1-o,id)+lower(1-i,o,id)))
                        +unit*mass*mass*lower(1-i,1-o,v.at(1-i));
                } else {
                    w=mu*(sq*lower(i,o,id)+unit*mass*(mass*lower(1-i,1-o,id)
                          -lower(1-i,o,v.at(o))-lower(i,1-o,v.at(i))));
                }
                return z-invU*invV*upper(x.k.at(b0))*w;
            });
        }
    }
};
} // namespace hepcat::sm_loop::pair_detail
