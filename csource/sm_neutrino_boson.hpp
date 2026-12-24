#pragma once

#include "amp_expression.hpp"
#include "sm_counterterms.hpp"
#include "sm_ew.hpp"
#include <filesystem>
#include <memory>
#include <string>
#include <map>
#include <utility>

namespace hepcat::sm_loop {
// For scattering the first boson named in the requested physical
// ordering is incident and the second one is outgoing.
enum class neutrino_channel { pair, scattering, anti_scattering };
struct neutrino_boson_expression {
    amp_expression tree,loop;
};
// Incoming AA, AZ, Ah, ZZ, Zh or hh. Outgoing neutrino then
// antineutrino. Use x,y,L for a vector and h for a scalar.
neutrino_boson_expression sew_neutrino_boson(const model&,const std::string& pair,
                                            const std::string& field,char first,char second,
                                            neutrino_channel=neutrino_channel::pair);

struct neutrino_boson_result {
    std::map<std::pair<char,char>,ct_value> linear;
    neutrino_channel channel=neutrino_channel::pair;
    // Doubled helicities in physical order. Only (-1,1) is active
    // in the two final slots of the massless model.
    ct_value helicity(int h1,int h2,int h3=-1,int h4=1) const;
};
class neutrino_boson {
    struct data;
    std::shared_ptr<data> p;
public:
    neutrino_boson(const model&,const std::string& pair,const std::string& field,ew_inputs,
                    neutrino_channel=neutrino_channel::pair);
    neutrino_boson_result evaluate(long double s,long double cosine) const;
    neutrino_boson_result evaluate(long double s,long double cosine,long double scale) const;
};
void export_neutrino_boson_spinas(const model&,const std::string& pair,const std::string& field,
                                   const std::filesystem::path&);
}
