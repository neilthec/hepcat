#pragma once
#include "sm_gluon_quark.hpp"
#include "sm_boson_pair_internal.hpp"

namespace hepcat::sm_loop::gluon_quark_detail {
inline boson_pair_detail::process order(const model& sm,const std::string& pair,const std::string& field) {
    if (sm.particle(field).color!=3) throw std::invalid_argument("Require an open quark line");
    if (pair=="W+G" || pair=="W-G") {
        auto p=boson_pair_detail::order(sm,pair.substr(0,2)+"A",field);
        p.second="G.+";
        return p;
    }
    if (pair!="GA" && pair!="GZ" && pair!="Gh" && pair!="GG")
        throw std::invalid_argument("Expected GA, GZ, Gh, GG or W+-G");
    auto p=boson_pair_detail::order(sm,std::string("A")+(pair=="GG"?'A':pair[1]),field);
    p.first="G.+";
    if (pair=="GG") p.second=p.first;
    return p;
}
gluon_quark_expression all_spins(const model&,const std::string& pair,const std::string& field);
} // namespace hepcat::sm_loop::gluon_quark_detail
