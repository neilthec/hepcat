#include "sm_real_transition.hpp"
#include "sm_real_trace.hpp"
#include "reduce.hpp"
#include <cmath>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using real_trace::polynomial;

// Each spin projection depends on a=(m-e M)^2/s and b=(m+e M)^2/s,
// with e=+1 for the vector, e=-1 for the axial coupling. Solve for the
// coefficients of 1,a,b,a b and check the full polynomial identity.
struct coefficient {
    long c0,ca,cb,cab;
    coefficient(polynomial f, int e) {
        c0=f[{0,0,0,0,0}];
        const long u=f[{0,0,0,1,0}], w=e*f[{1,0,0,0,0}];
        ca=(2*u-w)/4;
        cb=(2*u+w)/4;
        cab=f[{0,0,0,2,0}];
        if (u!=ca+cb || w!=2*(cb-ca) || f[{0,0,0,0,1}]!=u ||
            f[{0,0,0,0,2}]!=cab || f[{0,0,0,1,1}]!=-2*cab || f.size()!=7)
            throw std::logic_error("Nonfactorizing transition mass coefficient");
    }
    R value(R a, R b) const {
        return (c0+ca*a+(cb+cab*a)*b)/real_trace::scale;
    }
    Id expression(Algebra& g, Id a, Id b) const {
        auto q=[&](long c) {
            mpq_class r(c,real_trace::scale);
            r.canonicalize();
            return g.exact(r);
        };
        if (c0==-ca && cb==-cab)
            return g.mul({g.add({g.integer(1),g.mul({g.integer(-1),a})}),
                          g.add({q(c0),g.mul({q(cb),b})})});
        return g.add({q(c0),g.mul({q(ca),a}),g.mul({q(cb),b}),g.mul({q(cab),a,b})});
    }
};

struct kernel {
    coefficient born, sum_squared, squares;
    explicit kernel(int e):kernel(real_trace::reduction(false,e<0),e) {}
    kernel(const real_trace::reduction& t, int e):born(t.born,e),
        sum_squared(t.sum_squared,e),squares(t.squares,e) {}
    R evaluate(R a, R b, R soft, R t2, R xy2) const {
        return born.value(a,b)*soft+sum_squared.value(a,b)*t2+squares.value(a,b)*xy2;
    }
    amp_expression expression(int e) const {
        Algebra g;
        const auto s=g.atom("LoopS"),m=g.atom("m"),M=g.atom("M");
        const auto x=g.atom("s13"),y=g.atom("s23"),xy=g.mul({x,y});
        const auto minus=g.integer(-1);
        auto mass=[&](int sign){
            return g.mul({g.pow(g.add({m,g.mul({g.integer(sign),M})}),2),g.pow(s,-1)});
        };
        const auto a=mass(-e), b=mass(e);
        const auto t=g.add({x,y});
        const auto d=g.add({g.mul({xy,g.add({s,g.mul({minus,t})})}),
            g.mul({minus,t,g.add({g.mul({g.pow(m,2),y}),g.mul({g.pow(M,2),x})})})});
        const auto soft=g.mul({g.integer(4),s,born.expression(g,a,b),d,g.pow(xy,-2)});
        const auto hard=g.mul({g.pow(xy,-1),
            g.add({g.mul({sum_squared.expression(g,a,b),g.pow(t,2)}),
                   g.mul({squares.expression(g,a,b),g.add({g.pow(x,2),g.pow(y,2)})})})});
        return {g,g.add({soft,hard}),{"m","M","0"}};
    }
};
const kernel& vector_kernel() { static const kernel result(1); return result; }
const kernel& axial_kernel() { static const kernel result(-1); return result; }

real_transition_weights weights(R s, R m, R M, R soft, R t2, R xy2) {
    if (!(s>0 && m>=0 && M>=0 && std::isfinite(s) && std::isfinite(m) &&
          std::isfinite(M) && std::isfinite(t2) && std::isfinite(xy2) && std::isfinite(soft)))
        throw std::invalid_argument("Invalid transverse transition inputs");
    const R a=(m-M)*(m-M)/s, b=(m+M)*(m+M)/s;
    return {vector_kernel().evaluate(a,b,soft,t2,xy2),
            axial_kernel().evaluate(b,a,soft,t2,xy2)};
}

real_transition_weights radiation(R s, R m, R M, R x, R y, bool remainder) {
    if (!(std::isfinite(x) && std::isfinite(y) && x!=0 && y!=0))
        throw std::invalid_argument("Singular or invalid emission invariant");
    // Signed invariants allow either fermion to be crossed. Factor out x y
    // before squaring the soft denominator to avoid tiny fourth powers.
    const R xy2=x/y+y/x;
    const R d=(s-x-y)-(m*m*(1+y/x)+M*M*(1+x/y));
    return weights(s,m,M,remainder?0:4*(s/x)*(d/y),xy2+2,xy2);
}
} // namespace

real_transition_weights real_transition(R s,R m,R M,R x,R y) {
    return radiation(s,m,M,x,y,false);
}
real_transition_weights real_transition_born(R s,R m,R M) {
    return weights(s,m,M,s,0,0);
}
real_transition_weights real_transition_remainder(R s,R m,R M,R x,R y) {
    return radiation(s,m,M,x,y,true);
}
real_transition_weights angular_transition_remainder(R s,R m,R M,R t) {
    return weights(s,m,M,0,t,t-4);
}
real_transition_formula symbolic_real_transition() {
    return {vector_kernel().expression(1),axial_kernel().expression(-1)};
}
} // namespace hepcat::sm_loop
