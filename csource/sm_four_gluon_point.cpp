#include "sm_four_gluon_point.hpp"
#include "sm_gluon_cut.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
C contract_color(const gluon_color& x,const gluon_color& y) {
    // The norm of D_i is 23/3. Two distinct traces overlap by -4/3.
    C r{};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j)
        r+=std::conj(x[i])*y[j]*((i==j?23.L:-4.L)/3);
    return r;
}
}
four_gluon_rate color_sum(const four_gluon_spin& a) {
    return {contract_color(a.born,a.born).real(),2.L*contract_color(a.born,a.ir2),
            2.L*contract_color(a.born,a.ir),2.L*contract_color(a.born,a.loop)};
}

long double finite_square(const four_gluon_spin& a) {
    return contract_color(a.loop,a.loop).real();
}

four_gluon_rate four_gluon_point::average() const {
    four_gluon_rate result;
    for (const auto& item:linear) {
        const auto r=color_sum(item.second);
        result.born+=r.born/256;
        result.ir2+=r.ir2/256.L;
        result.ir+=r.ir/256.L;
        result.loop+=r.loop/256.L;
    }
    return result;
}

four_gluon_spin four_gluon_point::helicity(const std::array<int,4>& h) const {
    for (int j:h) if (j!=2 && j!=-2) throw std::invalid_argument("Expected doubled gluon helicities");
    four_gluon_spin out{};
    for (const auto& [s,f]:linear) {
        C w=.25L;
        for (unsigned i=0;i<4;++i)
            w*=s[i]=='y'?C(0,(i==0||i==3)?-1:1):C(-h[i]/2,0);
        for (auto p:{&four_gluon_spin::born,&four_gluon_spin::ir2,&four_gluon_spin::ir,&four_gluon_spin::loop})
            for (unsigned j=0;j<3;++j) (out.*p)[j]+=w*(f.*p)[j];
    }
    return out;
}

namespace {
void apply(const four_gluon_term& term,unsigned slot,moment_detail::tensor_event& event,
           four_gluon_spin& result,R& uv) {
    ew_term pole{};
    pole.uv=1;
    const auto v=event.evaluate_laurent(term.loop,{{"DeltaUV",pole}});
    uv=std::max(uv,std::abs(v.uv));
    if (std::abs(v.uv)>1.e-9L*(1+std::abs(v.finite)))
        throw std::domain_error("Uncancelled UV pole in gluon trace");
    result.born[slot]=event.evaluate(term.born).finite;
    result.loop[slot]=v.finite;
    result.ir2[slot]=v.ir2;
    result.ir[slot]=v.ir;
}
}
four_gluon_spin evaluate_four_gluon_spin(const model& sm,moment_detail::tensor_event& event,
                                         const std::string& spin,R& uv) {
    const auto f=sew_four_gluons(sm,spin);
    four_gluon_spin out{};
    for (unsigned i=0;i<3;++i) apply(f[i],i,event,out,uv);
    return out;
}

std::vector<four_gluon_point> evaluate_four_gluons(const model& sm,const ew_inputs& in,
        const std::vector<std::pair<R,R>>& grid) {
    std::vector<four_gluon_point> result(grid.size());
    std::vector<moment_detail::tensor_event> points;
    const auto g=model_alpha_s(sm);
    for (auto [e,z]:grid) {
        if (!(e>0 && std::isfinite(e) && std::abs(z)<1))
            throw std::invalid_argument("Expected a positive energy and interior angle");
        points.emplace_back(sm,in,e*e,z,g);
    }
    for (char a:{'x','y'}) for (char b:{'x','y'}) for (char c:{'t','y'}) for (char d:{'t','y'}) {
        const std::string spin{a,b,c,d};
        const auto f=sew_four_gluons(sm,spin);
        for (unsigned i=0;i<grid.size();++i) {
            auto& out=result[i].linear[spin];
            for (unsigned j=0;j<3;++j) apply(f[j],j,points[i],out,result[i].uv);
        }
    }
    return result;
}
} // namespace hepcat::sm_loop
