#pragma once
#include "sm_linked_spinas.hpp"

namespace hepcat::sm_loop::linked {
inline void spin_axis(const std::filesystem::path& path) {
    file(path/"spin_axis.hpp")<<R"cpp(#pragma once
#include <spinas.h>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace hepcat_axis {
using real=long double;
using complex=std::complex<real>;

// The first daughter defines the new z direction. Use a normalized
// two-component spinor for that direction. In the spin-one case use
// its symmetric square. h and m are twice the spin projections.
class direction {
    complex c,s;
    complex overlap(int h,int m) const {
        if (m>0) return h>0?std::conj(c):std::conj(s);
        return h>0?-s:c;
    }
public:
    direction(real cosine,real phi=0) {
        if (!(cosine>=-1 && cosine<=1) || !std::isfinite(phi))
            throw std::invalid_argument("Invalid daughter direction");
        const real t=std::sqrt((1-cosine)*(1+cosine))/2;
        const real p[]={.5L,t*std::cos(phi),t*std::sin(phi),cosine/2};
        spinas::particle axis(p,0);
        const auto u=axis.rangle();
        c=u.get(0);
        s=u.get(1);
    }
    complex rotate(int spin,int h,int m) const {
        if (spin<0 || spin>2 || h < -spin || h>spin || (spin+h)%2)
            throw std::invalid_argument("Invalid parent spin");
        if (m < -spin || m>spin || (spin+m)%2) return {};
        if (!spin) return 1;
        if (spin==1) return overlap(h,m);
        if (h && m) {const auto u=overlap(h,m); return u*u;}
        if (m) return std::sqrt(2.L)*overlap(1,m)*overlap(-1,m);
        if (h) return std::sqrt(2.L)*overlap(h,1)*overlap(h,-1);
        return std::norm(c)-std::norm(s);
    }
};

} // namespace hepcat_axis
)cpp";
}
} // namespace hepcat::sm_loop::linked
