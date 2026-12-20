#include "sm_pair_integrals.hpp"
#include "loop_integral.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop::pair_detail {
namespace {
using R=long double;
using moments=std::array<R,11>;

// Angular averages with weight (A - B cos(theta))^-2. The tensor part
// splits into the isotropic weight and a dyad along the weighted axis.
// Return J0, J1/B, J_perp and (J0 - 3 J_perp)/B^2. Work in units of A.
std::array<R,4> angular(R delta,R r) {
    const R j0=1/delta;
    R perp=0,along=0;
    if (r<.05L) {
        // The weighted axis may vanish inside the integral.
        for (int i=15;i>=0;--i) {
            perp=perp*r+1.L/(2*i+3);
            along=along*r+(2*i+2.L)/(2*i+5);
        }
    } else {
        const R t=std::sqrt(r);
        const R log=(std::log1p(t)-std::log(delta)/2)/t;
        perp=(log-1)/r;
        along=(j0-3*perp)/r;
    }
    return {j0,j0-perp,perp,along};
}

// The cut fixes the energy and length q. Combine the two remaining
// denominators with a single parameter x. For A=(s-U-V)/2 their
// discriminant divided by A^2 is (1-x)d0+x d1+h x(1-x).
struct cut {
    R root,q,E,A,d0,d1,h;
    using rule_type=std::vector<std::pair<R,R>>;
    moments integrate(const rule_type& rule) const {
        moments m{};
        for (int end:{0,1}) {
            const R d=end?d1:d0;
            const R slope=h+std::abs(d1-d0);
            // Resolve narrow forward peaks at either endpoint.
            const R range=std::log1p(slope/(2*d));
            for (auto [y,w]:rule) {
                const R u=range>0?d*std::expm1(range*y)/slope:y/2;
                const R jac=range>0?range*(u+d/slope):.5L;
                const R x=end?1-u:u,v=end?u:1-u;
                const R delta=v*d0+x*d1+h*x*v;
                const auto [j0,j1,perp,along]=angular(delta,std::max(0.L,1-delta));
                const R norm=w*jac*(2*std::acos(-1.L)*q/root)/(A*A);
                // Use the original chord basis (-p1,-P,-p3 or -p4).
                // time = -chord[1]/sqrt(s), axis = 2q(-x,1/2,-v)/A.
                const R time[3]={0,-1/root,0};
                const R axis[3]={-2*q*x/A,q/A,-2*q*v/A};
                m[0]+=norm*j0;
                m[1]-=norm*q*q*perp;
                for (int i=0;i<3;++i) {
                    m[2+i]+=norm*(E*j0*time[i]+q*j1*axis[i]);
                    for (int j=0;j<=i;++j) {
                        const R tt=(E*E*j0+q*q*perp)*time[i]*time[j];
                        const R tz=E*q*j1*(time[i]*axis[j]+time[j]*axis[i]);
                        m[5+i*(i+1)/2+j]+=norm*(tt+tz+q*q*along*axis[i]*axis[j]);
                    }
                }
            }
        }
        return m;
    }
    moments evaluate() const {
        static const auto first=loop_sewing::integral::unit_rule(12);
        static const rule_type rules[]={loop_sewing::integral::unit_rule(24),
                                        loop_sewing::integral::unit_rule(48),
                                        loop_sewing::integral::unit_rule(96)};
        auto prev=integrate(first);
        for (const auto& rule:rules) {
            auto cur=integrate(rule);
            bool pass=true;
            for (unsigned i=0;i<cur.size();++i) {
                const R scale=std::max(std::abs(cur[i]),cur[0]*(i==1?q*q:1));
                if (!(std::isfinite(cur[i]) && std::abs(cur[i]-prev[i])<=5.e-13L*scale))
                    pass=false;
            }
            if (pass) return cur;
            prev=cur;
        }
        throw std::runtime_error("Two-body cut failed angular refinement");
    }
};
} // namespace

// For these invariants the only open cut is through opposite massive
// links 0 and 2. The other pair is spacelike. Each external mass equals
// that of the adjacent fermion link, excluding external decay cuts.
// No particle labels or model-dependent couplings enter this test.
void pair_absorptive_cut(pair_tensor& result,const std::vector<R>& inv,
                         const std::vector<R>& m) {
    if (m.size()!=4 || !(m[0]>0 && m[2]>0) || inv[0]!=m[1] || inv[1]!=m[1]
        || inv[2]!=m[3] || inv[3]!=m[3]) return;
    const R a=m[1],b=m[3],s=inv[4],t=inv[5],U=m[0],V=m[2];
    if (!(s>4*std::max(a,b) && t<0)) return;
    const R limit=2*std::sqrt((s/4-a)*(s/4-b));
    if (std::abs(t+s/2-a-b)>limit) return;
    const R root=std::sqrt(s),lo=std::sqrt(U)+std::sqrt(V),hi=std::sqrt(U)-std::sqrt(V);
    if (s<=lo*lo) return;
    const R q2=((s-lo*lo)/s)*(s-hi*hi)/4;
    const R A=(s-U-V)/2,E=(s+U-V)/(2*root);
    // A^2 - 4 q^2 |p_i|^2 = U V + 4 q^2 m_i^2, without subtraction.
    const auto val=cut{root,std::sqrt(q2),E,A,(U*V+4*q2*b)/(A*A),
                      (U*V+4*q2*a)/(A*A),-4*q2*t/(A*A)}.evaluate();
    result.scalar.finite.imag(val[0]);
    result.metric.finite.imag(val[1]);
    for (unsigned i=0;i<3;++i) {
        result.vector[i].finite.imag(val[2+i]);
        for (unsigned j=0;j<=i;++j) {
            result.tensor[i][j].finite.imag(val[5+i*(i+1)/2+j]);
            result.tensor[j][i]=result.tensor[i][j];
        }
    }
}
} // namespace hepcat::sm_loop::pair_detail
