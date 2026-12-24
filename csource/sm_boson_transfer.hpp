#pragma once
#include "sm_boson_pair_sewing.hpp"

namespace hepcat::sm_loop::boson_pair_detail {

// Vector or scalar scattering on a physical fermion. The argument
// of the central current is the boson momentum transfer. Never use
// that invariant to build the external CM spinors.
struct transfer_frame {
    state first,second;
    S direct,crossed;
};

inline transfer_frame prepare_transfer(input& k,char first,char second,
                                                  int incident,int outgoing,bool dynamic) {
    const auto& m=k.mode;
    const auto s=k.s,r=k.E,z=k.z;
    const auto a=k.mass(m.first),b=k.mass(m.incident());
    const auto c=k.mass(m.second),d=k.mass(m.scattered());
    auto momentum=[&](S m1,S m2){
        return sqrt((s-(m1+m2)*(m1+m2))*(s-(m1-m2)*(m1-m2)))/(2*r);
    };
    const auto i=momentum(a,b),o=momentum(c,d);
    const auto e=(s+a*a-b*b)/(2*r),w=(s+c*c-d*d)/(2*r);
    const auto ci=sqrt((1+z)/2),si=sqrt((1-z)/2),x=2*ci*si;
    const auto pa=e+i,pb=r-e+i,pc=w+o,pd=r-w+o;
    const auto la=a*a/pa,lb=b*b/pb,lc=c*c/pc,ld=d*d/pd;
    const state X=k.incoming(m.first,first,e,i,1);
    const mat y{w+o*z,o*x,o*x,w-o*z};
    auto pol=second=='t'?'x':second;
    if (pol!='*' && polarizations(m.second).find(pol)==std::string::npos)
        throw std::invalid_argument("Invalid outgoing boson polarization");
    const auto axis=[&](char v){return pol=='*'?k.read(std::string("LoopInputSecond")+v):
        S(pol==(v=='X'?'x':v=='Y'?'y':'L'));};
    mat v{};
    if (m.second!="h") {
        v=axis('X')*mat{-x,z,z,x}+axis('Y')*mat{0,-1,1,0};
        if (!(c==0)) v=v+(axis('L')/c)*mat{o+w*z,w*x,w*x,o-w*z};
    }
    const state Y{m.second,c*c,-1*y,v};
    const mat beam{lb,0,0,pb},daughter{r-w-o*z,-o*x,-o*x,r-w+o*z};
    k.K=X.k+Y.k;
    k.p=m.anti?-1*daughter:beam;
    k.q=m.anti?beam:-1*daughter;
    k.s=(ld-lb)*(la-lc)-2*i*o*(1-z);
    const auto u=(lc-lb)*(la-ld)-2*i*o*(1+z);
    const auto h=dynamic?k.read("LoopInputFermion"):S(incident>0);
    const auto j=dynamic?k.read("LoopInputAntifermion"):S(outgoing>0);
    using pair=std::array<S,2>;
    auto column=[](S h,S p,S m){
        const auto a=sqrt(p),b=m/a;
        return pair{h*b+(1-h)*a,h*a+(1-h)*b};
    };
    auto anti=[](S h,S p,S m){
        const auto a=sqrt(p),b=m/a;
        return pair{h*a+(1-h)*b,-h*b-(1-h)*a};
    };
    if (m.anti) {
        k.spin={b,anti(h,pb,b),anti(j,pd,d),pair{h,1-h},
                pair{j*ci-(1-j)*si,j*si+(1-j)*ci}};
    } else {
        k.spin={d,column(j,pd,d),column(h,pb,b),pair{-j*si-(1-j)*ci,j*ci-(1-j)*si},
                pair{h-1,h}};
    }
    // The order of the two boson insertions follows the fermion
    // column. Reversing the charge interchanges the s and u channels.
    return {X,Y,m.anti?s:u,m.anti?u:s};
}

inline boson_pair_expression transfer_projection(input& k,char first,char second,
                                                  int incident,int outgoing,bool dynamic) {
    const auto& m=k.mode;
    const auto frame=prepare_transfer(k,first,second,incident,outgoing,dynamic);
    auto sew=[&](bool strong) {
        return dressing{k,strong,{}}.project(frame.first,frame.second,frame.direct,frame.crossed);
    };
    auto formula=[&](S value) {
        for (char pol:{first,second}) if (pol=='y') value=value*k.read("I");
        return amp_expression(k.a,value.get(k.a),{k.sm.particle(m.first).mass,
            k.sm.particle(m.incident()).mass,k.sm.particle(m.second).mass,
            k.sm.particle(m.scattered()).mass});
    };
    const auto [born,ew]=sew(false);
    const S qcd=k.sm.particle(m.row).color==3?sew(true).second:S(0);
    return {formula(born),formula(ew),formula(qcd)};
}
} // namespace hepcat::sm_loop::boson_pair_detail
