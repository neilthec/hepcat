#include "sm_gluon_current_point.hpp"
#include "sm_tensor_event.hpp"
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
std::vector<gluon_current_point> evaluate_gluon_current(const model& sm,const std::string& pair,
    const std::vector<std::pair<long double,long double>>& grid,const ew_inputs& in,long double alpha) {
    if (pair!="gA" && pair!="gZ" && pair!="gh")
        throw std::invalid_argument("Use gA, gZ or gh");
    const auto axes=fusion_axes(pair);
    const long double threshold=pair=="gA"?0:pair=="gZ"?in.mz:in.mh;
    // Limit live tensor tables for long scans. A spin expression is
    // released before constructing the next one.
    std::vector<gluon_current_point> result(grid.size(),{{axes,{}},{axes,{}}});
    for (std::size_t start=0;start<grid.size();start+=4) {
        std::vector<moment_detail::tensor_event> points;
        for (auto i=start;i<std::min(start+4,grid.size());++i) {
            const auto [e,z]=grid[i];
            // With three on-shell gluons a scalar end can retain
            // a massless exchange. The conserved vector and axial
            // currents have already canceled the corresponding link.
            if (!(e>threshold && std::isfinite(e) &&
                  (std::abs(z)<1 || (std::abs(z)==1 && sm.particle(pair=="gA"?"A.+":pair.substr(1)).spin2==2))))
                throw std::invalid_argument("Expected a physical two-body point away from exchange poles");
            points.emplace_back(sm,in,e*e,z,alpha);
        }
        for (char a:axes[0]) for (char b:axes[1]) for (char c:axes[2]) for (char d:axes[3]) {
            const std::string spin{a,b,c,d};
            const auto f=sew_gluon_current(sm,pair,spin);
            for (std::size_t i=0;i<points.size();++i) {
                auto evaluate=[&](const amp_expression& expr) {
                    auto x=points[i].evaluate(expr);
                    if (std::abs(x.uv)+std::abs(x.ir)>1e-10L*(1+std::abs(x.finite)))
                        throw std::domain_error("Uncancelled pole in three-gluon current");
                    return x.finite;
                };
                auto& out=result[start+i];
                out.symmetric.linear.emplace(spin,evaluate(f.symmetric));
                out.antisymmetric.linear.emplace(spin,evaluate(f.antisymmetric));
            }
        }
    }
    return result;
}
} // namespace hepcat::sm_loop
