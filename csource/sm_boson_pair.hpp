#pragma once

#include "amp_expression.hpp"
#include "sm_counterterms.hpp"
#include "sm_ew.hpp"
#include <array>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <tuple>
#include <vector>

namespace hepcat::sm_loop {
struct boson_pair_expression {
    amp_expression tree,ew,qcd;
};
boson_pair_expression sew_boson_pair(const model&,const std::string& pair,
        const std::string& field,char first,char second,int h3,int h4);
struct boson_pair_spin {
    ct_value ew,qcd;
};
struct boson_pair_result {
    using slot=std::tuple<char,char,int,int>;
    std::map<slot,boson_pair_spin> linear;
    boson_pair_spin helicity(int h1,int h2,int h3,int h4) const;
};
class boson_pair {
    struct data;
    std::shared_ptr<const data> p;
public:
    boson_pair(const model&,const std::string& pair,const std::string& field,ew_inputs);
    boson_pair_result evaluate(long double s,long double cosine) const;
    boson_pair_result evaluate(long double s,long double cosine,long double scale) const;
};
void export_boson_pair_spinas(const model&,const std::string& pair,const std::string& field,
                                   const std::filesystem::path&);
}
