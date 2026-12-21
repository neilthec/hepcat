#pragma once
#include "amp_expression.hpp"
#include "model.hpp"
#include <array>
#include <filesystem>
#include <string>
#include <vector>

namespace hepcat::sm_loop {
const std::vector<std::string>& charged_boson_channels();
std::array<std::string,4> charged_boson_axes(const std::string& key);
struct charged_boson_formula {
    amp_expression born,cycle,joined,insertion,local,loop,internal_w_derivative;
};
charged_boson_formula sew_charged_bosons(const model&,const std::string& channel,
                                        const std::string& spin,bool expand=false);
void write_charged_boson_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
