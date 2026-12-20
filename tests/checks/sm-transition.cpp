#include "sm_open_line.hpp"
#include "sm_real_transition.hpp"
#include "loop_integral.hpp"
#include <iomanip>
#include "model.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

using namespace hepcat;
using namespace sm_loop;
using R=long double;
using C=std::complex<R>;

// Independent phase-space integration of the pointwise real square.
// No angular projection from the inclusive routine enters this check.
R direct_real(const evaluated_line& f,R s,bool incoming) {
    const R m=f.mass,M=f.other_mass,P=incoming?M:std::sqrt(s),n=incoming?std::sqrt(s):M;
    const R wmax=1-(m+n)*(m+n)/(P*P);
    const R signed_born=transition_projection(f,incoming).born*(incoming?-2.L:1.L);
    const auto speed=[&](R t) {
        return std::sqrt((1-(m+n)*(m+n)/t)*(1-(m-n)*(m-n)/t));
    };
    const R pi=std::acos(-1.L),b0=speed(P*P),d=(m*m-n*n)/(P*P);
    const R u=b0/(1+d),v=incoming?0:b0/(1-d);
    R total=0;
    const auto rule=loop_sewing::integral::unit_rule(120);
    for (auto [i,wi]:rule) {
        const R w=wmax*(1-i*i),t=P*P*(1-w),b=speed(t);
        for (auto [j,wj]:rule) {
            const R z=std::cos(j*pi);
            const R x=P*P*w*(1+d/(1-w)-b*z)/2;
            const R y=incoming?-P*P*w:P*P*w-x;
            const auto r=real_transition(s,m,M,x,y);
            const R g=f.primary_coupling,a=f.axial_coupling;
            const R square=(g*g*r.vector+a*a*r.axial)/signed_born;
            const R soft=std::pow((u+v)/((1-u*z)*(1+v*z)),2)*(1-z*z)/w;
            total+=2*wmax*i*wi*wj*pi*std::sin(j*pi)*(P*P*w*b*square/(4*b0)-soft);
        }
    }
    return total;
}

int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply the model directory and charged-current CSV");
    const model sm(argv[1],1,"SM",4);
    const auto plus=sew_open_line(sm,"b","t","W+");
    const auto minus=sew_open_line(sm,"t","b","W-");
    R born=0,pole=0,finite=0;
    auto check=[](R& maximum,C value,C ref) {
        const R error=std::abs(value-ref)/std::max(1.L,std::abs(ref));
        maximum=std::max(error,maximum);
        if (!(error<3.e-10L)) {
            std::cerr.precision(16);
            std::cerr<<"Calculated "<<value<<", reference "<<ref<<'\n';
            throw std::runtime_error("Charged current mismatch");
        }
    };
    std::ifstream f(argv[2]);
    std::string row;
    std::getline(f,row);
    R integral=0;
    unsigned crossed=0,direct=0;
    while(std::getline(f,row)) {
        std::replace(row.begin(),row.end(),',',' ');
        std::istringstream data(row);
        std::string channel;
        R mt,mb,mw,mu,as,b,dd,ss,ff,d,single,v;
        if (!(data>>channel>>mt>>mb>>mw>>mu>>as>>b>>dd>>ss>>ff>>d>>single>>v))
            throw std::runtime_error("Malformed charged current reference");
        ew_inputs in;
        in.masses[0]=mt; in.masses[1]=mb; in.mw=mw; in.scale=mu;
        const R s=mw*mw;
        const auto a=evaluate_open_line(plus,sm,s,in,as);
        const auto r=evaluate_open_line(minus,sm,s,in,as);
        check(finite,a.primary.finite,r.primary.finite);
        check(finite,a.axial.finite,r.axial.finite);
        check(finite,a.momentum.finite,r.momentum.finite);
        check(finite,a.axial_momentum.finite,-r.axial_momentum.finite);
        const bool incoming=channel=="tbw";
        if (incoming) ++crossed;
        else if (channel=="wtb") ++direct;
        else throw std::runtime_error("Unexpected crossing");
        if (mu==(incoming?mt:mw)) {
            const auto p=inclusive_transition(plus,sm,s,incoming,in,as);
            auto varied=in;
            varied.scale*=2;
            const auto q=inclusive_transition(plus,sm,s,incoming,varied,as,.01L,160);
            std::cout<<std::setprecision(12)<<channel<<" mass "<<mt<<","<<mb
                     <<" B "<<p.born_width<<" V "<<p.virtual_finite
                     <<" S "<<p.soft_finite<<" R "<<p.real_remainder
                     <<" ratio "<<p.width/p.born_width<<'\n';
            check(integral,p.real_remainder,direct_real(a,s,incoming));
            check(integral,p.width/p.born_width,q.width/q.born_width);
        }
        const auto projection=transition_projection(a,incoming);
        const auto t=projection.ratio;
        const auto norm=2*a.loop_factor*projection.born;
        check(born,projection.born,b);
        check(pole,t.uv,0);
        check(pole,t.double_pole.real(),d);
        check(pole,t.single_pole.real(),single);
        check(finite,t.finite.real(),v);
        check(pole,norm*t.double_pole.real(),dd);
        check(pole,norm*t.single_pole.real(),ss);
        check(finite,norm*t.finite.real(),ff);
    }
    if (direct!=9 || crossed!=9) throw std::runtime_error("Incomplete W and top scan");
    std::cout<<"Real quadrature and scale "<<integral<<"\n";
    std::cout<<"W and top decays, worst Born "<<born<<", poles "<<pole<<", finite "<<finite<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
