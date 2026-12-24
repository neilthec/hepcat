#pragma once
#include "sm_pair_spin.hpp"
#include <type_traits>
#include "sm_two_mass_photon_kernel.hpp"

namespace hepcat::sm_loop::pair_detail {

// All momenta are two by two spinor products in the scattering plane.
// The external columns use the large component and m/large so a small
// but nonzero electron mass survives far above threshold.
template<class T> struct external_line {
    using matrix=dyad<T>;
    T m;
    std::array<T,2> left,right;
    std::array<T,2> row,col;

    T sandwich(int i,int j,matrix x) const {
        return left[i]*right[j]*(row[0]*(x.a*col[0]+x.b*col[1])
                               +row[1]*(x.c*col[0]+x.d*col[1]));
    }
    T scalar(bool odd) const {
        const matrix unit{1,0,0,1};
        return sandwich(0,1,unit)+(odd?-1:1)*sandwich(1,0,unit);
    }
    T vector(matrix x,bool odd) const {
        return sandwich(0,0,x)+(odd?-1:1)*sandwich(1,1,x.adj());
    }

    // Join two insertions, leaving one factor of loop momentum or a
    // mass. Scalar ends interchange the dotted and undotted labels.
    struct insertion {
        matrix x;
        T g[2];
        bool flips;
        matrix at(int i) const {return flips?x:x.at(i);}
    };
    T join(const insertion& a,const insertion& b,matrix momentum,T constant,T internal_mass) const {
        const matrix mass{internal_mass*constant,0,0,internal_mass*constant};
        T total{};
        for (int i:{0,1}) for (int j:{0,1}) {
            const int u=i^a.flips,v=j^b.flips;
            const auto link=u==v?momentum.at(1-u):mass;
            total=total+a.g[i]*b.g[v]*sandwich(i,j,a.at(i)*link*b.at(v));
        }
        return total;
    }
};

enum class exchange { photon,weak,higgs };
struct connection { exchange first,second; bool crossed; };
// One for each attachment of the loop photon. For two identical links
// the two choices of which photon to call the loop are the same integral.
template<class F> void connections(F visit) {
    using E=exchange;
    for (bool crossed:{false,true}) {
        visit(connection{E::photon,E::photon,crossed});
        for (auto e:{E::weak,E::higgs}) {
            visit(connection{E::photon,e,crossed});
            visit(connection{e,E::photon,crossed});
        }
    }
}

template<class T> struct virtual_spin {
    using matrix=dyad<T>;
    using line=external_line<T>;
    using insertion=typename line::insertion;
    const two_mass_parameters<T>& k;
    T z,root,ki,kf;
    matrix p,L,Q,P;
    line initial,final;
    bool spacelike_pair=false,reverse_second=false;
    T incident_s{};
    static T dot(matrix a,matrix b) {
        return (a.a*b.d+a.d*b.a-a.b*b.c-a.c*b.b)/2;
    }
    virtual_spin(const two_mass_parameters<T>& params,T cosine,std::array<int,4> h)
        :k(params),z(cosine) {
        using std::sqrt;
        root=sqrt(k.s);
        const T E=root/2,n=k.beam_mass,m=k.m;
        ki=sqrt(k.s/4-n*n);
        kf=sqrt(k.s/4-m*m);
        p={E+ki,0,0,n*n/(E+ki)};
        L={root,0,0,root};
        const T c=sqrt((1+z)/2),s=sqrt((1-z)/2),x=2*kf*c*s;
        Q={E+kf*z,x,x,E-kf*z};
        P=Q-L;
        auto direction=[](int sign,T a,T b) {
            return sign>0?std::array<T,2>{a,b}:std::array<T,2>{-b,a};
        };
        auto build=[&](T mass,T momentum,T a,T b,int f,int g,bool upper) {
            const T u=sqrt(E+momentum),v=mass/u;
            const std::array<T,2> particle{f>0?v:u,f>0?u:v};
            const std::array<T,2> anti{g>0?u:v,g>0?-v:-u};
            auto left=direction(f,a,b),right=direction(g,a,b);
            return upper?line{mass,anti,particle,right,left}:line{mass,particle,anti,left,right};
        };
        initial=build(n,ki,1,0,h[0],h[1],true);
        final=build(m,kf,c,s,h[2],h[3],false);
    }

    // Contraction with the two transverse vector form factors, the
    // independent momentum insertion, the scalar and axial divergence.
    struct projection {
        T tree;
        std::array<T,5> first,second;
        // Transverse projections. The mixed current is normalized with
        // the Z denominator and includes both assignments of the ends.
        T photon,mixing,weak;
        T weak_born,axial_product;
        // The last coefficient multiplies the finite angular moment
        // (pseudoscalar-axial)/s instead of the pseudoscalar projection.
        std::array<T,5> first_moments,second_moments;
    };
    projection vertices() const {
        const T vi=(k.beam_left+k.beam_right)/2,ai=(k.beam_left-k.beam_right)/2;
        const T vf=(k.final_left+k.final_right)/2,af=(k.final_left-k.final_right)/2;
        const T g=k.beam_charge*k.final_charge/k.s;
        const T d=1/(k.s-k.mz2);
        const matrix unit{1,0,0,1};
        auto contract=[&](bool a,bool b) {
            return trace<T>([&](matrix X,matrix Y){return initial.vector(X,a)*final.vector(Y,b);});
        };
        const T v0=contract(false,false),v1=contract(false,true);
        const T v2=contract(true,false),v3=contract(true,true);
        const T vv=(g+d*vi*vf)*v0,va=d*vi*af*v1;
        // Vector ends are conserved. Only the axial pair contributes
        // to the product of divergences. Retain it without dividing
        // by the transfer when contracting the full massive link.
        const T av=d*ai*vf*v2;
        const T axial=4*ai*af*k.beam_mass*k.m*initial.scalar(true)*final.scalar(true);
        const T aa_full=d*(ai*af*v3+axial/k.mz2);
        const T weak_born=d*vi*vf*v0+va+av+aa_full;
        const T mix=d*(k.beam_charge*(vf*v0+af*v1)+k.final_charge*(vi*v0+ai*v2));
        const T S=-k.beam_yukawa*k.final_yukawa*initial.scalar(false)*final.scalar(false)/(k.s-k.mh2);
        // For the individual projections, form the unit dyad directly.
        // In the elastic pairing L=2|p| sin(theta/2) N with det N=-1.
        // It has a finite directional limit even at zero transfer.
        T D{};
        if (!(axial==0)) {
            auto axis=unit;
            if (spacelike_pair) {
                using std::sqrt;
                const T c=sqrt((1+z)/2),d=sqrt((1-z)/2);
                axis={d,-c,-c,-d};
            }
            D=(spacelike_pair?1:-1)*ai*af*initial.vector(axis,true)*final.vector(axis,true)/k.mz2;
        }
        const T aa=aa_full-D;
        const matrix half=spacelike_pair?matrix{L.a/2,L.b/2,L.c/2,L.d/2}:(root/2)*unit;
        const matrix a=p-half,b=Q-half;
        const T moment1=initial.scalar(false)*((g+d*vi*vf)*final.vector(a,false)
                                                  +d*vi*af*final.vector(a,true));
        const T moment2=final.scalar(false)*((g+d*vi*vf)*initial.vector(b,false)
                                                  +d*ai*vf*initial.vector(b,true));
        return {weak_born+g*v0+S,{vv+va,av+aa,moment1,S,D},{vv+av,va+aa,moment2,S,D},
                g*v0,mix,weak_born-D,weak_born,axial,
                {vv+va,av+aa_full,moment1,S,axial/k.mz2},
                {vv+av,va+aa_full,moment2,S,axial/k.mz2}};
    }

    T mass2(exchange e) const {
        return e==exchange::photon?T(0):e==exchange::weak?k.mz2:k.mh2;
    }
    T transfer(bool crossed) const {
        if (spacelike_pair) {
            if (crossed!=reverse_second) return incident_s;
            const T dm=k.m*k.m-k.beam_mass*k.beam_mass;
            return dm*dm/incident_s-2*ki*kf*(1+z);
        }
        if constexpr (std::is_floating_point_v<T>) {
            // Rationalize the small transfer at a forward or backward end.
            const T a=k.beam_mass*k.beam_mass,b=k.m*k.m,B=2*ki*kf;
            return -(a-b)*(a-b)/(k.s/2-a-b+B)-B*(1+(crossed?-z:z));
        } else {
            return k.m*k.m+k.beam_mass*k.beam_mass-k.s/2+(crossed?2:-2)*ki*kf*z;
        }
    }

    // Apply the longitudinal identity to the sum of both photon
    // attachments on each line. The inverse-link terms cancel between
    // them since the neutral end commutes with electric charge. Only
    // the product of the two axial divergences remains in addition to
    // the ordinary dual-dyad contraction. No on-shell condition is
    // imposed on the loop momentum.
    template<class F> T pair(exchange e,F product) const {
        const matrix unit{1,0,0,1};
        auto scalar=[&](int sign) {return product(insertion{unit,{1,T(sign)},true},
                                                      insertion{unit,{1,T(sign)},true});};
        if (e==exchange::higgs) return -k.beam_yukawa*k.final_yukawa*scalar(1);
        const bool weak=e==exchange::weak;
        T r=trace<T>([&](matrix x,matrix y) {
            return product(insertion{x,{weak?k.beam_left:k.beam_charge,weak?k.beam_right:k.beam_charge},false},
                           insertion{y,{weak?k.final_left:k.final_charge,weak?k.final_right:k.final_charge},false});
        });
        if (weak) r=r+(k.beam_left-k.beam_right)*(k.final_left-k.final_right)
                    *k.m*k.beam_mass/k.mz2*scalar(-1);
        return r;
    }

    // The two open fermion lines are affine in the same loop momentum.
    // Keep the constant and momentum slots independent until contraction.
    template<class Term,class Sink>
    void moments(bool crossed,unsigned removed,Term term,Sink add) const {
        // Number the chords of the surviving integral in cyclic order.
        std::array<matrix,3> shifts;
        int n=0;
        if (!(removed&1)) shifts[n++]=T(-1)*p;
        shifts[n++]=T(-1)*L;
        if (!(removed&2)) shifts[n++]=crossed?T(-1)*Q:P;
        add(0,0,term(1,{},1,{}));
        add(-1,-1,trace<T>([&](matrix a,matrix b){return term(0,a,0,b);}));
        for (int i=1;i<=n;++i) {
            const auto x=shifts[i-1];
            add(i,0,term(0,x,1,{})+term(1,{},0,x));
            for (int j=1;j<=i;++j) {
                const auto y=shifts[j-1];
                const auto r=term(0,x,0,y);
                add(i,j,i==j?r:r+term(0,y,0,x));
            }
        }
    }

    template<class Pair,class Sink>
    void sew_product(bool crossed,T upper_mass,T lower_mass,Pair join_pair,Sink add) const {
        moments(crossed,0,[&](T a,matrix x,T b,matrix y) {
            const auto r=a*p-x;
            const auto R=crossed?b*Q-y:b*P+y;
            return join_pair(0,[&](const insertion& A,const insertion& B){
                return join_pair(1,[&](const insertion& C,const insertion& D) {
                    return initial.join(C,A,r,a,upper_mass)*
                           final.join(crossed?B:D,crossed?D:B,R,b,lower_mass);
                });
            });
        },add);
    }
    template<class Sink> void sew(connection c,Sink add) const {
        sew_product(c.crossed,k.beam_mass,k.m,[&](int i,auto product) {
            return pair(i?c.second:c.first,product);
        },add);
    }
};
} // namespace hepcat::sm_loop::pair_detail
