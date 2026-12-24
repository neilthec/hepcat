#pragma once
#include "sm_gluon_cut.hpp"
#include "sm_neutral_pair.hpp"
#include "sm_pair_gluon.hpp"
#include "model.hpp"
#include "reduce.hpp"
#include <optional>

namespace hepcat::sm_loop {

// q qbar -> l lbar, including active neutrino pairs. CPT reverses both
// pairs and interchanges particle and antiparticle within each pair.
// Thus cos(theta) is unchanged. Both the Born and loop are in the
// phase convention of the reversed reaction. Do not conjugate the cuts.
inline std::array<int,4> reversed_pair_spins(const std::array<int,4>& h) {
    return {-h[3],-h[2],-h[1],-h[0]};
}

inline amp_expression quark_lepton_coefficient(const model& sm,const std::string& beam,
        const std::string& field,std::array<int,4> h,const std::string& kind) {
    const auto& m=sm.particle(beam).mass;
    const auto& n=sm.particle(field).mass;
    const auto spins=reversed_pair_spins(h);
    if (kind!="born" && kind!="qcd" && kind!="ew")
        throw std::invalid_argument("Select born, ew or qcd for quarkleptons");
    auto original=[&]() -> amp_expression {
        if (kind=="qcd") return sew_pair_gluon(sm,field,beam,spins).loop;
        const auto x=n=="0"?sew_neutral_pair(sm,field,beam,spins):sew_pair_nlo(sm,field,beam,spins);
        return kind=="born"?x.born:x.loop;
    }();
    Algebra a(&sm.algebra());
    return amp_expression(a,validation_detail::import_expression(a,original),{m,m,n,n});
}

class quark_leptons {
    using R=long double;
    std::optional<weak_pair> charged_;
    std::optional<neutral_pair> neutral_;
    pair_gluon strong_;
public:
    quark_leptons(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
        :strong_(sm,field,beam,in,model_alpha_s(sm)) {
        if (sm.particle(field).mass=="0") neutral_.emplace(sm,field,beam,in);
        else charged_.emplace(sm,field,beam,in);
    }
    R beam_mass() const {return strong_.mass();}
    R mass() const {return strong_.beam_mass();}

    neutral_transfer_result evaluate(R s,R z) const {
        const auto gluon=strong_.evaluate(s,z);
        neutral_transfer_result out;
        out.amplitudes.resize(16);
        auto fill=[&](const auto& ew) {
            for (unsigned i=0;i<16;++i) {
                std::array<int,4> h{};
                for (unsigned j=0;j<4;++j) h[j]=i&(8>>j)?1:-1;
                if (neutral_ && (h[2]!=-1 || h[3]!=1)) continue;
                const auto spins=reversed_pair_spins(h);
                const auto v=ew.helicity(spins);
                const auto g=gluon.helicity(spins);
                auto& p=out.amplitudes[i];
                p.born=v.born;
                p.ew=correction(v.loop);
                p.strong=correction(g.loop);
                // The single Kronecker delta gives three nonzero color
                // assignments out of nine. Average all four incident spins.
                out.born+=p.born*p.born/12;
                out.ew=out.ew+(p.born/6)*p.ew;
                out.strong=out.strong+(p.born/6)*p.strong;
            }
        };
        if (neutral_) fill(neutral_->evaluate(s,z));
        else fill(evaluate_pair_nlo(*charged_,s,z));
        return out;
    }
private:
    static ct_value correction(ct_value x) {return x;}
    template<class V> static ct_value correction(const V& x) {
        return {{},{},x.single_pole,x.finite};
    }
};
} // namespace hepcat::sm_loop
