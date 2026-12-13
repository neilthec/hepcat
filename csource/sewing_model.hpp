#pragma once
#include "sewing_blocks.hpp"

namespace hepcat {
// The four-point rows calibrate local terms once. The construction consumes
// only blocks. Keep the original tables separate for independent checks.
struct sewing_model {
    generation::matched_vertices blocks;
    std::vector<std::vector<std::string>> inputs;
    model four_point;
    model elementary;
};

sewing_model make_sewing_model(const model& elementary, const model& complete_four);
void write_sewing_model(const std::filesystem::path& directory, unsigned elementary_number,
                        unsigned four_number, const std::filesystem::path& output);

// Merge the complete lower amplitudes for residue checks only. Explicit
// verification inputs override rows in the sewing tables.
model sewing_validation_model(const sewing_model&, const model* lower = nullptr);
} // namespace hepcat
