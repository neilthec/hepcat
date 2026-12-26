// Regression for a vanishing lower amplitude with several color invariants.
// Run hepcat-sm-nine-zero-color <directory containing model 1>.
#include "hepcat.hpp"
#include "generation_plan.hpp"
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace hepcat;

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("Expected a model directory");
    const model elementary(argv[1], 1, "SM", 3);
    const std::vector<std::string> lower{"G.+", "G.+", "G.+", "G.-"};
    const std::vector<std::string> legs{"G.+", "G.+", "G.+", "u", "U"};
    auto with_factor = [&](const char* value) {
        return elementary.with_factorization_amplitude(lower, amp_expression(value, {"0", "0", "0", "0"}));
    };
    const auto zero = with_factor("0");
    if (generation::channel_plans(zero, legs).size() != 1 ||
        !generation::channel_plans(elementary, legs).empty())
        throw std::logic_error("An explicitly zero channel and an unavailable one must remain distinct");
    amplitude process(legs, elementary, zero);
    process.generate_factorization_products(1);
    if (!process.factorization_products().empty())
        throw std::logic_error("An explicitly zero factor contributed to a channel");

    // A nonzero scalar in place of a four-adjoint tensor is still ambiguous.
    try {
        amplitude malformed(legs, elementary, with_factor("1"));
        malformed.generate_factorization_products(1);
    } catch (const std::exception& e) {
        if (std::string(e.what()).find("ambiguous vertex color invariant") == std::string::npos) throw;
        std::cout << "PASS: zero factor and nonzero color ambiguity\n";
        return 0;
    }
    throw std::logic_error("Accepted an ambiguous nonzero tensor");
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
