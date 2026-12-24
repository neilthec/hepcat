#pragma once
#include "sm_pair_charged_spin.hpp"
#include "sm_semileptonic_inputs.hpp"

namespace hepcat::sm_loop::pair_detail::charged {

// a b -> a' b', with the current flowing from the first beam to
// its partner. The wave functions stay in physical CM order. Only
// the column and row slots follow the direction of the fermion line.
struct weak_scattering {
    const model_particle &a,&b,&c,&d;
    bool anti1,anti2;
    weak_scattering(const model& sm,const std::string& first,const std::string& second)
        :a(sm.particle(first)),b(sm.particle(second)),
         c(charged_partner(sm,a).partner),d(charged_partner(sm,b).partner),
         anti1(first!=a.name),anti2(second!=b.name) {
        if (a.name==b.name || a.name==d.name)
            throw std::invalid_argument("Use the coherent neutral and charged pairing for one doublet");
        auto end=[&](const model_particle& f){return charged_partner(sm,f).link;};
        if (end(anti1?c:a)!=end(anti2?b:d))
            throw std::invalid_argument("The two currents do not conserve charge");
    }
    bool allowed(std::array<int,4> h) const {
        auto active=[](const auto& f,bool anti,int sign){return f.mass!="0" || sign==(anti?1:-1);};
        return active(a,anti1,h[0]) && active(b,anti2,h[1]) &&
               active(c,anti1,h[2]) && active(d,anti2,h[3]);
    }

    template<class Project>
    auto project(const model& sm,Algebra& algebra,std::array<int,4> h,Project emit) const {
        using std::sqrt;
        const symbolic::inputs inputs(sm,algebra);
        auto mass=[&](const auto& f){return S(algebra,inputs.mass(f.name));};
        const S m1=mass(a),m2=mass(b),m3=mass(c),m4=mass(d);
        const S s(algebra,algebra.atom("LoopS")),z(algebra,algebra.atom("LoopCosTheta"));
        two_mass_parameters<S> k{};
        k.s=s;
        spin state(k,z,h);
        const S r=state.root;
        auto momentum=[&](S x,S y) {
            return sqrt((s-(x+y)*(x+y))*(s-(x-y)*(x-y)))/(2*r);
        };
        const S ki=momentum(m1,m2),kf=momentum(m3,m4);
        state.ki=ki;
        state.kf=kf;
        const S e1=(s+m1*m1-m2*m2)/(2*r),e3=(s+m3*m3-m4*m4)/(2*r);
        const S p1=e1+ki,p2=r-e1+ki,p3=e3+kf,p4=r-e3+kf;
        const S l1=m1*m1/p1,l2=m2*m2/p2,l3=m3*m3/p3,l4=m4*m4/p4;
        const S co=sqrt((1+z)/2),si=sqrt((1-z)/2),x=2*kf*co*si;
        const mat incoming{p1,0,0,l1},outgoing{e3+kf*z,x,x,e3-kf*z};
        const auto total=state.L;
        state.L=incoming-outgoing;
        state.p=anti1?S(-1)*outgoing:incoming;
        state.Q=anti2?incoming-total:total-outgoing;
        state.P=anti2?outgoing-total:total-incoming;
        using pair=std::array<S,2>;
        auto f=[](int j,S m,S p) {
            const auto w=sqrt(p);
            return j>0?pair{m/w,w}:pair{w,m/w};
        };
        auto g=[](int j,S m,S p) {
            const auto w=sqrt(p);
            return j>0?pair{w,-m/w}:pair{m/w,-w};
        };
        if (anti1) {
            state.initial={m1,g(h[0],m1,p1),g(h[2],m3,p3),h[0]>0?pair{0,1}:pair{-1,0},
                           h[2]>0?pair{-si,co}:pair{-co,-si}};
        } else {
            state.initial={m3,f(h[2],m3,p3),f(h[0],m1,p1),h[2]>0?pair{co,si}:pair{-si,co},
                           h[0]>0?pair{1,0}:pair{0,1}};
        }
        if (anti2) {
            state.final={m4,g(h[1],m2,p2),g(h[3],m4,p4),h[1]>0?pair{1,0}:pair{0,1},
                         h[3]>0?pair{co,si}:pair{-si,co}};
        } else {
            state.final={m2,f(h[3],m4,p4),f(h[1],m2,p2),h[3]>0?pair{-si,co}:pair{-co,-si},
                         h[1]>0?pair{0,1}:pair{-1,0}};
        }
        // Keep the mass corrections to t and u even in a collinear limit.
        const S t=(l4-l2)*(l1-l3)-2*ki*kf*(1-z);
        const S u=(l3-l2)*(l1-l4)-2*ki*kf*(1+z);
        const bool like=anti1==anti2;
        return emit(transfer(sm,algebra,anti1?c:a,anti1?a:c,anti2?b:d,anti2?d:b,
                             state,t,like?u:s,like?s:u,false));
    }
};
} // namespace hepcat::sm_loop::pair_detail::charged
