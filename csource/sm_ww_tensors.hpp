#pragma once
#include "sm_pair_integrals.hpp"
#include "sm_counterterms.hpp"
#include <cmath>
#include <map>

namespace hepcat::sm_loop::ww_detail {
// Cache the scalar and tensor coefficients for one kinematic point.
// The angular shifts depend on the spinors and are assembled separately.
struct ww_tensors {
    using R=long double;
    using V=ct_value;
    R scale;
    std::map<std::pair<std::vector<R>,std::vector<R>>,pair_tensor> cache;
    V operator()(const std::vector<R>& s,const std::vector<R>& m,int i,int j) {
        auto [it,fresh]=cache.try_emplace(std::make_pair(s,m));
        auto& t=it->second;
        if (fresh) {
            if (m.size()>1) t=pair_integrals(s,m,scale);
            else if (m.at(0)>0) {
                t.scalar.uv=m[0];
                t.scalar.finite=m[0]*(1+std::log(scale*scale/m[0]));
            }
        }
        const auto& x=i<0?t.metric:i==0?t.scalar:j==0?t.vector[i-1]:t.tensor[i-1][j-1];
        if (x.double_pole!=V::number{}) throw std::domain_error("Unexpected W pair double pole");
        return {{},x.uv,x.ir,x.finite};
    }
};
} // namespace hepcat::sm_loop::ww_detail
