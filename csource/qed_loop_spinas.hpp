#pragma once

#include "qed_loop_formula.hpp"
#include <spinas.h>
#include <stdexcept>
#include <vector>

namespace hepcat::qed_loop {

// A set of real, positive-energy photons. The first 'incoming' particles
// enter the reaction. The others leave it. Cache both spinors once per point
// so different helicities can use the same physical momenta.
class spinas_photons {
  public:
    using four_momentum=std::array<ldouble,4>;
    explicit spinas_photons(const std::vector<four_momentum>& p,unsigned incoming=2)
        : incoming_(incoming) {
        if (incoming>p.size() || p.size()<2)
            throw std::invalid_argument("Invalid photon multiplicity");
        for (const auto& k:p) {
            if (!(k[0]>0)) throw std::invalid_argument("Expected positive photon energy");
            spinas::particle photon(k.data(),0);
            // HEPCAT's loop momentum is the lower dyad p^0 - p.sigma.
            // For a SPINAS angle column (c,s) its columns are proportional
            // to (conj(s),-c). Reverse only the angle end in HEPCAT when
            // crossing so the resulting dyad carries -p.
            const auto a=photon.rsquare(), b=photon.rangle();
            const real sign=angle_.size()<incoming?1:-1;
            angle_.push_back({sign*value(a.get(0)),sign*value(a.get(1))});
            square_.push_back({value(b.get(0)),value(b.get(1))});
        }
        // Maximize the magnitude of the reference bracket for each leg.
        for (const auto& a:angle_) {
            real best=0;
            unsigned ref=0;
            for (unsigned j=0;j<angle_.size();++j) {
                const auto& r=angle_[j];
                const auto size=std::abs(a[0]*r[1]-a[1]*r[0]);
                if (size>best) { best=size; ref=j; }
            }
            if (!best) throw std::invalid_argument("All photon references are collinear");
            references_.push_back(ref);
        }
    }

    // Call with physical helicities +1 or -1 on both sides of the reaction.
    std::vector<external> states(const std::vector<int>& helicities) const {
        if (helicities.size()!=angle_.size())
            throw std::invalid_argument("Supply one physical helicity per photon");
        std::vector<external> legs;
        legs.reserve(angle_.size());
        for (unsigned i=0;i<angle_.size();++i) {
            const int h=helicities[i];
            if (h!=1 && h!=-1) throw std::invalid_argument("Expected photon helicity +1 or -1");
            const int crossed=i<incoming_?h:-h;
            const auto& ref=(crossed>0?angle_:square_)[references_[i]];
            legs.push_back(helicity_photon(angle_[i],square_[i],crossed,ref));
        }
        return legs;
    }

    using evaluator=prepared_loop (*)(const one_loop&,const std::vector<external>&);
    prepared_loop prepare(evaluator generated,const one_loop& engine,
                          const std::vector<int>& helicities) const {
        if (!generated) throw std::invalid_argument("Missing QED loop evaluator");
        return generated(engine,states(helicities));
    }

  private:
    unsigned incoming_;
    std::vector<spinor> angle_,square_;
    std::vector<unsigned> references_;
};
} // namespace hepcat::qed_loop
