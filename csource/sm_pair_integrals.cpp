#include "sm_pair_integrals.hpp"
#include "collier_lock.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

extern "C" void hepcat_pair_init();
extern "C" int hepcat_pair_tensor(int,int,const long double*,const long double*,
                                  long double,long double*);

namespace hepcat::sm_loop {
namespace pair_detail {
void pair_absorptive_cut(pair_tensor&,const std::vector<long double>&,
                         const std::vector<long double>&);
}

pair_tensor pair_integrals(const std::vector<long double>& s,
                           const std::vector<long double>& m2,long double mu,bool cubic_triangle) {
    if (cubic_triangle && m2.size()!=3)
        throw std::invalid_argument("Cubic moments require a triangle");
    const auto n=m2.size();
    if (n<2 || n>4 || s.size()!=n*(n-1)/2)
        throw std::invalid_argument("Expected bubble, triangle or box invariants and masses");
    if (!(mu>0 && mu*mu>0 && std::isfinite(mu*mu)))
        throw std::invalid_argument("Expected a finite positive scale");
    for (auto m:m2)
        if (!std::isfinite(m) || m<0)
            throw std::invalid_argument("Expected nonnegative finite squared masses");
    for (auto x:s)
        if (!std::isfinite(x)) throw std::invalid_argument("Expected finite pair invariants");

    // Each independent coefficient occupies four complex slots. The
    // Fortran bridge fills only the lower triangle, row by row.
    long double values[17*8]{};
    {
        const auto lock=integrals::lock_collier(hepcat_pair_init);
        const int error=hepcat_pair_tensor(int(n),cubic_triangle?3:2,s.data(),m2.data(),mu*mu,values);
        if (error) throw std::runtime_error("COLLIER coefficient error "+std::to_string(error));
    }
    for (auto x:values)
        if (!std::isfinite(x)) throw std::runtime_error("Nonfinite pair integral");
    auto entry=[&](unsigned index) {
        const auto* z=&values[8*index];
        return pair_laurent{{z[0],z[1]},{z[2],z[3]},{z[4],z[5]},{z[6],z[7]}};
    };
    pair_tensor out{};
    out.scalar=entry(0);
    out.metric=entry(1);
    unsigned slot=5;
    for (unsigned i=0;i<n-1;++i) {
        out.vector[i]=entry(2+i);
        for (unsigned j=0;j<=i;++j)
            out.tensor[i][j]=out.tensor[j][i]=entry(slot++);
    }
    if (cubic_triangle) {
        for (int i=0;i<2;++i) out.metric_vector[i]=entry(11+i);
        for (int i=0;i<4;++i) out.cubic[i]=entry(13+i);
    }
    pair_detail::pair_absorptive_cut(out,s,m2);
    return out;
}

} // namespace hepcat::sm_loop
