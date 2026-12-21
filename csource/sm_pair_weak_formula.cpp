#include "sm_pair_ordered_spin.hpp"
#include "sm_pair_ordered.hpp"
#include "sm_pair_weak_box.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_weak_kernel.hpp"

namespace hepcat::sm_loop {
namespace {
template<bool restore>
auto weak_formula(const model& sm,const std::string& beam,const std::string& field,
                  std::array<int,4> h,bool isolate=false,bool exchange_rows=false) {
    for (int sign:h) if (sign!=1 && sign!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    using S=photon_detail::scalar;
    Algebra a(&sm.algebra());
    auto get=[&](Id id){return S(a,id);};
    const auto pi=get(a.atom("Pi"));
    const pair_detail::ordered_spin lines({sm,beam,field,h,isolate,exchange_rows},a);
    const auto& k=lines.k;
    const auto& spin=lines.spin;
    std::array<S,4> neutral{},charged{},all{};
    for (const auto& c:pair_detail::weak_cycles(sm,beam,field,a,k,get,isolate)) {
        auto& sum=c.charged?charged:neutral;
        for (unsigned mask=0;mask<(restore?4:1);++mask) {
            c.integral(spin,mask,[&](std::vector<S> q,std::vector<S> masses) {
                std::vector<Id> args(2);
                for (auto x:q) args.push_back(x.get(a));
                for (auto x:masses) args.push_back(x.get(a));
                const auto head=masses.size()==4?"LoopPairD":masses.size()==3?"LoopPairC":"LoopPairB";
                auto add=[&](int i,int j,S w) {
                    if (w==0) return;
                    args[0]=a.integer(i);
                    args[1]=a.integer(j);
                    sum[mask]=sum[mask]+w*get(a.call(head,args));
                };
                if (mask) c.restore(spin,mask,add);
                else c.sew(spin,add);
            });
        }
    }
    for (unsigned i=0;i<(restore?4:1);++i) {
        neutral[i]=neutral[i]/(16*pi*pi);
        charged[i]=charged[i]/(16*pi*pi);
        all[i]=neutral[i]+charged[i];
    }
    const auto& n=sm.particle(beam).mass;
    const auto& m=sm.particle(field).mass;
    auto expr=[&](S x){return amp_expression(a,x.get(a),{n,n,m,m});};
    const auto born=expr(spin.vertices().tree);
    if constexpr (restore) {
        auto pieces=[&](const auto& t) {
            return weak_pieces<amp_expression>{expr(t[0]),expr(t[1]),expr(t[2]),expr(t[3]),
                                              expr(t[0]+t[1]+t[2]+t[3])};
        };
        return weak_product_expression{born,pieces(neutral),pieces(charged),pieces(all)};
    } else {
        return weak_box_expression{born,expr(neutral[0]),expr(charged[0]),expr(all[0])};
    }
}
}
weak_box_expression sew_pair_weak_boxes(const model& sm,const std::string& beam,
                                        const std::string& field,std::array<int,4> h) {
    return weak_formula<false>(sm,beam,field,h);
}
weak_product_expression sew_pair_weak_products(const model& sm,const std::string& beam,
                                               const std::string& field,std::array<int,4> h) {
    return pair_detail::pairing{sm,beam,field,h}.boxes();
}
weak_product_expression pair_detail::pairing::boxes() const {
    return weak_formula<true>(sm,beam,field,helicity,isolate,exchange_rows);
}
} // namespace hepcat::sm_loop
