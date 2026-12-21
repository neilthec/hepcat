#pragma once
#include "amp_expression.hpp"
#include "model.hpp"
#include <array>
#include <filesystem>
#include <string>

namespace hepcat::sm_loop {
struct neutral_elastic_formula {
    amp_expression born,cycle,joined,insertion,local,loop;
};
std::array<std::string,4> neutral_elastic_axes(const std::string&);
neutral_elastic_formula sew_neutral_elastic(const model&,const std::string& key,
                                            const std::string& spin,bool expand=false);
void write_neutral_elastic_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
