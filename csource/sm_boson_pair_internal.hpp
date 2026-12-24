#pragma once
#include "sm_boson_pair.hpp"
#include "sm_semileptonic_inputs.hpp"
#include "sm_neutrino_boson_links.hpp"
#include <algorithm>

namespace hepcat::sm_loop::boson_pair_detail {
inline bool charged(const std::string& x) {return x=="W+" || x=="W-";}
inline std::string species(char c) {return c=='A'?"A.+":std::string(1,c);}
inline std::string polarizations(const std::string& x) {
    if (charged(x)) return "xyL";
    if (x=="G.+") return "xy";
    return neutrino_detail::polarizations(x.at(0));
}
struct process {
    std::string first,second,row,column;
    bool reversed=false;
    bool transfer=false,anti=false;
    std::string incident() const {return anti?row:column;}
    std::string scattered() const {return anti?column:row;}
    std::string final3() const {return reversed?column:row;}
    std::string final4() const {return reversed?row:column;}
};
inline process order(const model& sm,const std::string& pair,const std::string& field) {
    const auto& f=sm.particle(field);
    if (sm.is_feynman() || sm.has_sewing_flags() || f.spin2!=1 || (f.color!=1 && f.color!=3))
        throw std::invalid_argument("Expected a fermion and the elementary SM model");
    if (const auto cut=pair.find('_');cut!=std::string::npos) {
        // Both boson labels are physical. Only the outgoing boson is
        // crossed to an incoming field at its interaction.
        auto label=[](std::string x) {
            if (x=="A") return std::string("A.+");
            if (x=="Z" || x=="h" || charged(x)) return x;
            throw std::invalid_argument("Invalid external electroweak boson");
        };
        auto first=label(pair.substr(0,cut)),last=label(pair.substr(cut+1));
        if (charged(last)) last=sm.antiparticle(last);
        const bool anti=f.name!=field;
        const bool change=charged(first)!=charged(last);
        if (charged(first) && first==last)
            throw std::invalid_argument("Inconsistent charged boson crossing");
        if (!charged(first) && !charged(last) && f.mass=="0")
            throw std::invalid_argument("Use the neutral neutrino scattering client");
        const auto& other=change?pair_detail::charged::charged_partner(sm,f).partner:f;
        const auto& row=anti?f:other;
        const auto& col=anti?other:f;
        if (change && pair_detail::charged::charged_partner(sm,col).link!=(charged(first)?first:last))
            throw std::invalid_argument("The incident fermion cannot absorb this charge");
        return {first,last,row.name,col.name,false,true,anti};
    }
    if (pair.size()==2) {
        if (pair[0]>pair[1] || f.name!=field || f.mass=="0")
            throw std::invalid_argument("Order the neutral bosons as A, Z, h and choose a massive fermion");
        for (char x:pair) neutrino_detail::polarizations(x);
        return {species(pair[0]),species(pair[1]),field,field};
    }
    if (pair=="W+W-" && field==f.name) return {"W+","W-",field,field};
    if (pair.size()!=3 || !charged(pair.substr(0,2))) throw std::invalid_argument("Unknown boson pair");
    neutrino_detail::polarizations(pair[2]);
    const bool reversed=pair[1]=='-';
    if (field!=(reversed?f.antiname:f.name)) throw std::invalid_argument("Use up-type particle for W+ and antiparticle for W-");
    std::string partner;
    for (auto& v:sm.vertices()) {
        const auto& legs=v.legs;
        if (legs.size()!=3 || legs[2]!="W+" || legs[1]!=f.antiname) continue;
        if (!partner.empty()) throw std::invalid_argument("Expected one charged partner");
        partner=legs[0];
    }
    if (partner.empty()) throw std::invalid_argument("Expected the up-type member of a doublet");
    return {pair.substr(0,2),species(pair[2]),reversed?partner:f.name,reversed?f.name:partner,reversed};
}
boson_pair_expression all_spins(const model&,const std::string& pair,const std::string& field);
}
