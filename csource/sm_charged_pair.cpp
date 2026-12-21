#include "sm_charged_pair.hpp"
#include "sm_open_line.hpp"
#include "loop_integral.hpp"
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using rule=std::vector<std::pair<R,R>>;
using loop_sewing::integral::unit_rule;
constexpr R pi=3.141592653589793238462643383279502884L;
R sq(R x) {return x*x;}

// Angular moments of the two neutral exchanges. Keep the odd moment even
// for a total cross section: it multiplies the odd soft interference.
struct born_moments {
    R vector=0,axial=0,odd=0;
    R total() const {return vector+axial;}
};
born_moments moments(const pair_photon_evaluator& k,R t) {
    const R b2=1-4*k.m*k.m/t,b=std::sqrt(b2);
    const R scale=k.weight*b*t/(4*pi);
    born_moments out;
    for (int sign:{1,-1}) {
        const R g=(sign>0?k.beam_left:k.beam_right)/(t-k.mz2);
        const R v=k.beam_charge*k.final_charge/t+g*(k.final_left+k.final_right)/2;
        const R a=g*(k.final_left-k.final_right)/2;
        out.vector+=scale*sq(v)*(1-b2/3);
        out.axial+=scale*sq(a)*2*b2/3;
        out.odd+=scale*sign*b*v*a;
    }
    return out;
}

// w = 2 E_gamma / sqrt(s), q^2 = (1-w)s. The test function of the
// plus distributions is zero below pair threshold. Integrate the tail
// from W to 1 analytically. The factor of two counts both incident ends.
void initial_state(charged_pair_rate& out,const pair_photon_evaluator& k,R W,
                   R L,R LF,const rule& nodes) {
    const R B=out.born,F=sq(k.beam_charge)/(8*pi*pi);
    R j0=2*B*std::log(W),j1=B*sq(std::log(W));
    for (auto [t,weight]:nodes) {
        const R u=sq(t*t),w=W*u*(2-u),dw=W*8*t*t*t*(1-u);
        const R delta=(1+sq(1-w))*moments(k,k.s*(1-w)).total()-2*B;
        j0+=weight*dw*delta/w;
        j1+=weight*dw*delta/w*std::log(w);
    }
    // The epsilon part of the splitting function cancels the angular
    // remainder. The double pole multiplies Gamma(1-e)^2/Gamma(1-2e).
    out.initial={2*F*B,2*F*(L*B-j0),F*((L*L-pi*pi/3)*B-2*L*j0+4*j1)};
    const R pole=2*F*(j0+1.5L*B);
    out.counterterm={0,pole,(L-LF)*pole};
}

// After the full orientation average there are two independent decay
// weights. Reuse the transverse decay integration, with *both* exchanges
// already present in the coherent coefficients of the two weights.
integrated_photon final_state(const massive_pair_formula& f,const model& sm,
                              const pair_photon_evaluator& k,const born_moments& b,
                              ew_inputs in,R beta,R fraction,R& remainder) {
    const R F=sq(k.final_charge)/(8*pi*pi);
    auto line=f.final[1].photon.value().vertex;
    auto contribution=[&](bool axial,R weight) {
        if (weight==0) return R(0);
        line.primary_coupling=amp_expression(axial?"0":"1",{"0","0","0"});
        line.axial_coupling=amp_expression(axial?"1":"0",{"0","0","0"});
        const auto r=inclusive_pair(line,sm,k.s,in,model_alpha_s(sm),fraction);
        return weight*(r.soft_finite+r.real_remainder);
    };
    const auto soft=integrated_soft_pair(beta,std::sqrt(k.s)*beta*beta/2,in.scale);
    const R v=contribution(false,b.vector);
    const R a=contribution(true,b.axial);
    remainder=F*(v+a-soft.finite*b.total());
    return {0,F*soft.single_pole*b.total(),F*(v+a)};
}

// H(epsilon) is w d sigma_IF/dw at w=0, with w^(-2 epsilon) and
// (mu^2/s)^epsilon stripped off. For u = cos(beam,fermion), only B_odd u
// survives. At fixed u the four-dimensional soft average is -4 atanh(b u).
// To differentiate the angular measure, first average u in d dimensions.
// About the photon axis the transverse azimuth then has <cos^2>=1/(2-2e).
// Undo the change of the Born measure at the end, keeping physical spins.
std::pair<R,R> soft_interference(const pair_photon_evaluator& k,R beta,R odd,const rule& nodes) {
    const R norm=k.beam_charge*k.final_charge*odd/(pi*pi);
    R h=0,derivative=0;
    for (auto [t,weight]:nodes) {
        const R u=1-sq(t*t), jac=4*t*t*t, sin2=sq(t*t)*(1+u);
        const R log=std::log(4/sin2);
        const R fixed=-4*u*std::atanh(beta*u);
        const R rotated=-2*beta*sin2/(1-sq(beta*u));
        h+=weight*jac*fixed;
        derivative+=weight*jac*((log+1)*rotated-(log-2)*fixed);
    }
    return {norm*h,norm*derivative};
}

integrated_photon interference(const pair_photon_evaluator& k,const charged_pair_options& opt,
                               R beta,R odd,R L,const rule& nodes,R& hard) {
    const auto [h,dh]=soft_interference(k,beta,odd,nodes);
    const R W=beta*beta;
    // All dependence on the azimuth is at most cubic in transverse
    // components. After azimuthal averaging the collinear denominators
    // cancel and three Gauss points suffice for the remaining beam angle.
    const auto beams=unit_rule(3);
    hard=0;
    for (auto [t,wt]:nodes) {
        const R w=W*(1-t*t),b=beta*t/std::sqrt(1-w),d=k.s*w;
        auto sample=[&](R c) {
            R sum=0;
            const R x=d*(1-b*c)/2,y=d-x;
            for (auto [q,wq]:beams) {
                const R z=2*q-1;
                for (int j=0;j<4;++j) {
                    const R phi=(2*j+1)*pi/4;
                    const R value=opt.interference?d*d*opt.interference(x,y,z,phi):
                        k.scaled(x,y,z,phi).interference/(1-z*z);
                    sum+=wq*value/4;
                }
            }
            return sum;
        };
        // The even part is (A+B c^2)/(1-b^2 c^2). Integrate it
        // analytically so that the soft limit matches h even at high boosts.
        const R A=sample(0),c=.8L;
        const R B=((sample(c)+sample(-c))*(1-sq(b*c))/2-A)/sq(c);
        const R J=std::atanh(b)/b;
        const R K=b<.001L?1.L/3+b*b/5:(J-1)/(b*b);
        const R density=b*(A*J+B*K)/(256*pi*pi*pi*sq(k.s));
        hard+=wt*2*W*t*(density-h)/w;
    }
    return {0,-h/2,hard+h*(std::log(W)-L/2)-dh/2};
}
} // namespace

charged_pair_rate integrate_charged_pair(const massive_pair_formula& f,const model& sm,
                                        R s,ew_inputs in,charged_pair_options opt) {
    const auto k=make_pair_photon(f,sm,s,in);
    const R muF=opt.factorization_scale==0?std::sqrt(s):opt.factorization_scale;
    if (!(muF>0 && std::isfinite(muF) && in.scale>0 && std::isfinite(in.scale)
          && opt.order>=8 && opt.order<=256 && k.beam_charge!=0))
        throw std::invalid_argument("Require charged beams, positive scales and order 8 to 256");
    if (4*k.m*k.m<=k.mz2 && k.mz2<=s)
        throw std::invalid_argument("Real radiation crosses the zero-width Z pole");
    const auto nodes=unit_rule(opt.order);
    const R W=1-4*sq(k.m)/s,beta=std::sqrt(W);
    const R L=2*std::log(in.scale/std::sqrt(s)),LF=2*std::log(muF/std::sqrt(s));
    const auto b=moments(k,s);
    charged_pair_rate out{};
    out.born=b.total();
    pair_detail::charged_virtual(out,f,sm,s,in,opt);
    initial_state(out,k,W,L,LF,nodes);
    out.final=final_state(f,sm,k,b,in,beta,opt.current.cutoff_fraction,out.final_remainder);
    out.interference=interference(k,opt,beta,b.odd,L,nodes,out.interference_remainder);
    for (auto p:{out.initial,out.final,out.interference,out.counterterm}) {
        out.real.double_pole+=p.double_pole;
        out.real.single_pole+=p.single_pole;
        out.real.finite+=p.finite;
    }
    out.inclusive=out.born+out.virt.finite+out.real.finite;
    if (!std::isfinite(out.inclusive)) throw std::runtime_error("Nonfinite charged pair rate");
    return out;
}
} // namespace hepcat::sm_loop
