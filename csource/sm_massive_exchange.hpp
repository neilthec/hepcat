#pragma once
#include "model.hpp"
#include "reduce.hpp"

namespace hepcat::sm_loop::exchange_detail {
// x=det K, w=M^2. A contracts both ends directly. B contracts each
// end with K. Both include the same pair of couplings and exchange sign.
// The two-point dyad has coefficients T and H, with parallel=T-x*H.
// Form H from moments before projection. Dividing T-parallel by x would
// introduce an artificial pole even in a channel with only massive links.
template<class T> struct massive_link {
    T x,w,A,B;
    T born() const {return (A-B/w)/(x-w);}
    T mass_variation() const {return (born()+B/(w*w))/(x-w);}
    T insertion(T transverse,T dyad) const {
        return B*dyad/(w*w)-mass_variation()*transverse;
    }
};

// Only T receives the real on-shell mass subtraction. It cancels out
// of H. No bare-field residue acts on the internal ends.
struct projection {
    Id photon_h,mixed_h,zt,zh,wt,wh,higgs;
};
projection closed_fermions(Algebra&,const model&,Id transfer);
projection closed_bosons(Algebra&,const model&,Id transfer);
} // namespace hepcat::sm_loop::exchange_detail
