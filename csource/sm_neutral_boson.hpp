#pragma once
#include "amp_expression.hpp"
#include "model.hpp"
#include <array>
#include <filesystem>
#include <string>
#include <vector>

namespace hepcat::sm_loop {
// The first two particles enter along the positive and negative z axes.
// All on-shell neutral four-boson multisets without a Born term.
const std::vector<std::string>& neutral_channels();
std::array<std::string,4> neutral_axes(const std::string& key);
struct neutral_boson_formula {
    amp_expression cycle,joined,amplitude;
};
neutral_boson_formula sew_neutral_bosons(const model&,const std::string& key,
                                    const std::string& linear_spin,bool expand=false);
void write_neutral_boson_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
