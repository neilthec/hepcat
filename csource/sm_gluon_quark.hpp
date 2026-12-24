#pragma once
#include "sm_boson_pair.hpp"
#include "sm_tensor_event.hpp"

namespace hepcat::sm_loop {
using gluon_quark_expression=std::vector<boson_pair_expression>;
// Color components 1..3 are (T^a T^b), (T^b T^a), delta_ab I
// for two gluons. The single gluon has one coefficient for T^a.
gluon_quark_expression sew_gluon_quark(const model&,const std::string& pair,
    const std::string& field,char first,char second,int h3,int h4);
struct gluon_quark_spin {
    ct_value::number tree{};
    moment_detail::tensor_laurent ew,qcd;
};
using gluon_quark_colors=std::vector<gluon_quark_spin>;
struct gluon_quark_result {
    using slot=boson_pair_result::slot;
    std::map<slot,gluon_quark_colors> linear;
    // For crossed scattering only. Canonical fusion infers the average
    // from the adjoint color basis and the number of final-spin slots.
    unsigned beam_states=0;
    gluon_quark_colors helicity(int h1,int h2,int h3,int h4) const;
    gluon_quark_spin sum() const;
};
class gluon_quark {
    struct data;
    std::shared_ptr<const data> p;
public:
    gluon_quark(const model&,const std::string& pair,const std::string& field,ew_inputs);
    gluon_quark_result evaluate(long double s,long double cosine) const;
    gluon_quark_result evaluate(long double s,long double cosine,long double scale) const;
};
// Sum all colors for one spin. Returns |B|^2 and 2 B* V in each sector.
gluon_quark_spin interfere(const gluon_quark_colors&);
void export_gluon_quark_spinas(const model&,const std::string& pair,const std::string& field,
                               const std::filesystem::path&);
} // namespace hepcat::sm_loop
