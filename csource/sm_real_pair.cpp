#include "sm_real_pair.hpp"
#include "reduce.hpp"
#include "sm_real_trace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
// At equal masses each reduced coefficient is linear in m^2/s.
struct kernel {
    using coefficient=std::array<long,2>;
    coefficient born{}, sum_squared{}, squares{};
    long divisor;
    kernel(bool scalar, bool axial): divisor(real_trace::scale*(scalar?1:3)) {
        const real_trace::reduction exact(scalar,axial);
        auto equal=[](const real_trace::polynomial& terms) {
            std::array<long,3> c{};
            for (auto& [d,value]:terms) c.at(d[0]+d[3]+d[4])+=value;
            if (c[2]) throw std::logic_error("Unexpected quartic equal-mass term");
            return coefficient{c[0],c[1]};
        };
        born=equal(exact.born);
        sum_squared=equal(exact.sum_squared);
        squares=equal(exact.squares);
    }
    R evaluate(R u, R eikonal, R t2, R xy2) const {
        auto value=[&](coefficient c){ return c[0]+c[1]*u; };
        return (value(born)*eikonal+value(sum_squared)*t2+value(squares)*xy2)/divisor;
    }

    amp_expression expression() const {
        Algebra g;
        const auto s=g.atom("LoopS"), m2=g.pow(g.atom("m"),2);
        const auto x=g.atom("s13"), y=g.atom("s23"), t=g.add({x,y});
        const auto xy=g.mul({x,y}), t2=g.pow(t,2), xy2=g.add({g.pow(x,2),g.pow(y,2)});
        const auto d=g.add({g.mul({xy,g.add({s,g.mul({g.integer(-1),t})})}),
                            g.mul({g.integer(-1),m2,t2})});
        auto exact=[&](long h){
            mpq_class q(h,divisor);
            q.canonicalize();
            return g.exact(q);
        };
        auto value=[&](coefficient c,Id one,Id u){
            return g.add({g.mul({exact(c[0]),one}),g.mul({exact(c[1]),u})});
        };
        const auto one=g.integer(1), u=g.mul({m2,g.pow(s,-1)});
        const auto soft=g.mul({g.integer(4),value(born,s,m2),d,g.pow(xy,-2)});
        const auto hard=g.mul({g.pow(xy,-1),g.add({g.mul({value(sum_squared,one,u),t2}),
                                                   g.mul({value(squares,one,u),xy2})})});
        return {g,g.add({soft,hard}),{"m","m","0"}};
    }
};
struct spin_sums {
    kernel scalar{true,false}, vector{false,false}, axial{false,true};
};
const spin_sums& sums() {
    static const spin_sums result;
    return result;
}
real_pair_weights evaluate_pair(R s, R mass, R s13, R s23, bool remainder) {
    if (!(s>0 && mass>=0 && s13>0 && s23>0 && std::isfinite(s)))
        throw std::invalid_argument("Expected positive invariants and a nonnegative mass");
    // Keep the two energy fractions separately in asymmetric splittings.
    const R u=mass*mass/s, t=(s13+s23)/s, z=s13/(s13+s23), w=s23/(s13+s23);
    const R product=z*w, d=std::fma(product,1-t,-u);
    if (!(t>0 && t<=1 && product>0 && d>=-1.e-11L*product))
        throw std::invalid_argument("Outside the three-particle phase space");
    const R eikonal=remainder ? 0 : 4*std::max(0.L,d)/((product*t)*(product*t));
    const R t2=1/product, xy2=(z*z+w*w)/product;
    const auto& f=sums();
    const auto evaluate=[&](const kernel& a){ return a.evaluate(u,eikonal,t2,xy2); };
    return {evaluate(f.scalar),evaluate(f.vector),evaluate(f.axial)};
}
} // namespace

real_pair_weights real_pair(R s, R mass, R s13, R s23) {
    return evaluate_pair(s,mass,s13,s23,false);
}
real_pair_weights real_pair_remainder(R s, R mass, R s13, R s23) {
    return evaluate_pair(s,mass,s13,s23,true);
}
real_pair_weights angular_remainder(R s, R mass, R v) {
    if (!(s>0 && std::isfinite(s) && mass>=0 && 4*mass*mass<=s && v>=0 && v<1))
        throw std::invalid_argument("Invalid pair invariant, mass or velocity");
    // (x+y)^2/(xy) = 4/(1-v^2 z^2). The second symmetric combination
    // (x^2+y^2)/(xy) differs by -2 at every angle.
    return angular_pair_moment(s,mass,v>0 ? 8*std::atanh(v)/v : 8);
}
real_pair_weights angular_pair_moment(R s,R mass,R t2) {
    if (!(s>0 && std::isfinite(s) && mass>=0 && 4*mass*mass<=s && std::isfinite(t2)))
        throw std::invalid_argument("Invalid pair moment");
    const R u=mass*mass/s;
    const auto& f=sums();
    const auto evaluate=[&](const kernel& a){ return a.evaluate(u,0,t2,t2-4); };
    return {evaluate(f.scalar),evaluate(f.vector),evaluate(f.axial)};
}
real_pair_formula symbolic_real_pair() {
    const auto& f=sums();
    return {f.scalar.expression(),f.vector.expression(),f.axial.expression()};
}
} // namespace hepcat::sm_loop
