// Generate a matched pair of sewing models from ordinary HEPCAT tables.
// From the repository root, after building hepcat-write-sewing-model:
//   hepcat-write-sewing-model models 1 2 tests/results/sm-sewing
#include "sewing_model.hpp"

#include <charconv>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {
constexpr auto usage =
    "hepcat-write-sewing-model --flags MODELS CUBIC_NUMBER CATALOG_NUMBER\n"
    "  Discover four-point sewing inputs and update only the catalog flags.\n"
    "  Example: hepcat-write-sewing-model --flags models 1 2\n"
    "hepcat-write-sewing-model MODELS CUBIC_NUMBER FOUR_POINT_NUMBER OUTPUT\n"
    "  Read cubic interactions and complete four-point amplitudes from MODELS.\n"
    "  Write the cubic model (1) and selected four-point inputs (2) to a new directory.\n"
    "  Example for the Standard Model\n"
    "    hepcat-write-sewing-model models 1 2 tests/results/sm-sewing\n";

unsigned model_number(std::string_view text) {
    unsigned value = 0;
    const char* end = text.data() + text.size();
    const auto number = std::from_chars(text.data(), end, value);
    if (number.ec != std::errc{} || number.ptr != end || !value)
        throw std::invalid_argument("Model numbers must be positive integers.");
    return value;
}
}

int main(int argc, char** argv) try {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << usage;
        return 0;
    }
    if (argc != 5) {
        std::cerr << usage;
        return 2;
    }
    if (std::string_view(argv[1]) == "--flags") {
        const auto number = model_number(argv[4]);
        const auto count = hepcat::update_sewing_flags(argv[2], model_number(argv[3]), number);
        std::cout << "Catalog " << number << " uses " << count << " four-point sewing inputs.\n";
        return 0;
    }
    hepcat::write_sewing_model(argv[1], model_number(argv[2]), model_number(argv[3]), argv[4]);
    std::cout << "Wrote sewing models 1 and 2 to " << argv[4] << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
